##### Function to extract the updated simmaps of the grafted phylogenies into a single flat list #####

####################################
#       Author: Maël Doré          #
#  Contact: mael.dore@gmail.com    #
####################################

## Rationale:
  # With the argument 'simmap' and 'return_simmap = TRUE', the grafting functions store the updated stochastic map
  # of each grafted phylogeny in its element '$simmap' (a "simmap", or a list of "simmap"s with one per trait).
  # Phylogenies grafted with different maps or simulations have different topologies and/or branch lengths,
  # so their updated simmaps cannot be gathered in a "multiSimmap" (stochastic maps of a same tree).
  # This function is a simple wrapper that extracts them as a flat list of simmaps,
  # named and ordered as the phylogenies returned by flatten_grafted_phylogenies().

### 1/ Flatten the updated simmaps of the grafted phylogenies ####

#' @title Flatten the updated simmaps of grafted phylogenies into a single list
#'
#' @description Extracts the **updated stochastic maps** (simmaps) stored in the `$simmap` element of the grafted phylogenies
#' and returns them as a single flat list, named after their grafted phylogenies and ordered by map, then by simulation within each map
#' (the same names and order as the phylogenies returned by [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies]).
#'
#' The updated simmaps are only available if the phylogenies were grafted with the argument `simmap` and `return_simmap = TRUE`.
#' The arguments `maps` and `simulations` can be used to keep only specific maps and/or simulations, as in [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies],
#' and `trait` can be used to keep the simmaps of some of the traits when the phylogenies were grafted with the maps of several traits.
#'
#' With the maps of **several traits**, the output is a list with one element per trait, named after the traits,
#' each element being a list of simmaps named after the phylogenies, as for a single trait.
#'
#' @param phy_grafted The output of [`phylograftR::graft_missing_taxa()`][graft_missing_taxa], [`phylograftR::graft_missing_clades()`][graft_missing_clades]
#'   or [`phylograftR::graft_missing_taxa_and_clades()`][graft_missing_taxa_and_clades] with the elements `$simmap`:
#'   a list with one element per stochastic map (each a `"phylo"` or a `"multiPhylo"`), a `"multiPhylo"`, or a `"phylo"`.
#' @param maps Character vector. Names of the maps to keep (the names of the elements of the list, as in the column `map` of the attribute `"phylogenies"`).
#'   Default is `NULL`, which keeps all the maps.
#' @param simulations Integer vector. Indices of the simulations to keep (the numbers in the names `"sim_k"` of the phylogenies, which are the same in each map:
#'   `1` for the first simulation of each map, etc.). Default is `NULL`, which keeps all the simulations.
#' @param trait Integer or character vector. With the maps of **several traits** (their `$simmap` is a list of simmaps named after the traits):
#'   positions or names of the traits whose simmaps are extracted. The traits are returned in the order given.
#'   Default is `NULL`, which extracts the simmaps of **all the traits** available.
#'
#' @details The updated simmap of a grafted phylogeny maps the states along the branches of **this phylogeny** (backbone and grafted lineages): it has the same edges as the phylogeny.
#' **The grafted phylogenies are expected to differ in topology and/or branch lengths** (the grafted lineages are not placed at the same position in each map and each simulation),
#' so the simmaps are returned as a plain list, and not as a `"multiSimmap"`, which is a set of stochastic maps of a **single** phylogeny.
#' Do not use the list with functions that require the same phylogeny for all the maps (e.g., [phytools::densityMap()]).
#' The simmaps are meant to be summarized one by one (e.g., the time spent in each state, the states of the grafted tips) or plotted with [phytools::plotSimmap()].
#'
#' The phylogenies are taken in the order of the input (map by map, then simulation by simulation).
#' **If two phylogenies have the same name, the names are made unique with a warning** (as in [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies]).
#'
#' **The function stops if some selected phylogenies have no `$simmap`**: use the argument `simmap` and `return_simmap = TRUE` (default) in the grafting function,
#' and do not remove the simmaps with `keep_simmap = FALSE` in [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies] beforehand.
#' A warning is raised if a simmap does not match its phylogeny (e.g., if tips were removed from the phylogeny after the grafting).
#'
#' @return
#'  * With the map of a **single trait**: a named list with one element per phylogeny selected, in the order of the input, each being its updated simmap (an object of class `"simmap"`).
#'  * With the maps of **several traits**: a named list with one element per trait selected (named after the traits, with `"trait_<i>"` if the simmaps are not named),
#'    each being a list of simmaps with one element per phylogeny selected, as for a single trait.
#'
#'   If `phy_grafted` is an object of class `"phylo"`, the lists of simmaps have a single element.
#'   Each list of simmaps (and the top-level list with several traits) has the following attributes, as the output of [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies]:
#'  * `"phylogenies"`: data.frame with one row per simmap, in the order of the list, with the columns `name`, `map` (`NA` if no map was used), `simulation` (index of the simulation) and `seed` (`NA` if unknown).
#'  * `"seeds"`: named integer vector with the seed of each phylogeny (`NULL` if the seeds are unknown, i.e., if the grafting was run with `seed = NULL`).
#'  * `"failed"`: data.frame with the simulations that failed in the maps kept, with the columns `map`, `seed` and `reason` (0 row if none). Not filtered by `simulations`.
#'  * `"failed_maps"`: data.frame with the maps dropped from the output of the grafting function because none of their simulations could be obtained, with the columns `map` and `reason` (0 row if none).
#'
#' @seealso Other functions from phylograftR:
#'  * [`phylograftR::flatten_grafted_phylogenies()`][flatten_grafted_phylogenies] to flatten the grafted phylogenies themselves into a single `"multiPhylo"`.
#'  * [`phylograftR::plot_grafted()`][plot_grafted] to plot a grafted phylogeny with its updated simmap.
#'  * [`phylograftR::extract_grafting_info()`][extract_grafting_info] to extract the grafting positions, ages, and the states of the grafted lineages.
#'
#' @export
#'
#' @author Maël Doré
#'
#' @examples
#' # --- Prepare data --- #
#'
#' # Load backbone phylogeny, associated simmap, and missing taxa list
#' data(toy_backbone)
#' data(toy_simmap)
#' data(toy_missing_taxa_list_with_allowed_states)
#'
#' # Create a toy backbone phylogeny, with a set of 3 stochastic maps of a trait
#' set.seed(118)
#' tip_states <- phytools::getStates(toy_simmap, type = "tips")
#' toy_multiSimmap <- phytools::make.simmap(toy_backbone, tip_states,
#'                                          model = "ER", nsim = 3, message = FALSE)
#'
#' # --- Graft missing taxa --- #
#'
#' # Graft with the 3 maps and 2 simulations per map as constraints:
#' # the output is a list with one element per map hosting 2 simulations each.
#' grafted_list <- graft_missing_taxa(phy = toy_backbone,
#'                               missing_taxa_list = toy_missing_taxa_list_with_allowed_states,
#'                               simmap = toy_multiSimmap, allowed_states = c("blue", "green"),
#'                               method = "BD_clades", nb_simulations = 2,
#'                               verbose = FALSE, seed = 1234)
#' names(grafted_list)
#'
#' # --- Flatten the updated simmaps --- #
#'
#' # Extract the 6 updated simmaps in a single list, named after the grafted phylogenies
#' grafted_simmaps <- flatten_grafted_simmaps(grafted_list)
#' names(grafted_simmaps)
#' # The map, simulation and seed of each simmap are stored as an attribute
#' attr(grafted_simmaps, "phylogenies")
#'
#' # The grafted phylogenies differ among maps and simulations (different grafting positions and ages),
#' # so the simmaps do not share the same branches (do not use the list as a "multiSimmap"):
#' # the branch lengths of the first two grafted phylogenies are not the same
#' isTRUE(all.equal(grafted_simmaps[[1]]$edge.length, grafted_simmaps[[2]]$edge.length))
#'
#' # Time spent in each state in each grafted phylogeny
#' time_per_state <- t(sapply(grafted_simmaps, function (x) colSums(x$mapped.edge)))
#' round(time_per_state, 1)
#'
#' # --- Subset the simmaps --- #
#'
#' # Keep the first simulation of two maps only
#' simmaps_subset <- flatten_grafted_simmaps(grafted_list, maps = c("map_1", "map_3"),
#'                                           simulations = 1)
#' names(simmaps_subset)
#'
#' # Plot the updated simmap of the first grafted phylogeny
#' colors_per_state <- c(blue = "blue", green = "green3", red = "red")
#' phytools::plotSimmap(grafted_simmaps[[1]], colors = colors_per_state, fsize = 0.5, ftype = "i")
#'
#' # --- Several traits --- #
#'
#' # Graft with the maps of two traits: each phylogeny has one updated simmap per trait
#' data(toy_simmap_elevation)
#' data(toy_missing_taxa_list_with_two_traits)
#' grafted_two_traits <- graft_missing_taxa(phy = toy_backbone,
#'                                          missing_taxa_list = toy_missing_taxa_list_with_two_traits,
#'                                          simmap = list(color = toy_simmap,
#'                                                        elevation = toy_simmap_elevation),
#'                                          allowed_states = list(c("blue", "green"), NULL),
#'                                          nb_simulations = 2, verbose = FALSE, seed = 4)
#'
#' # The output is a list with one element per trait, each a list of simmaps (one per phylogeny)
#' simmaps_two_traits <- flatten_grafted_simmaps(grafted_two_traits)
#' names(simmaps_two_traits)
#' names(simmaps_two_traits$elevation)
#'
#' # Extract the simmaps of one trait only, by name or by position
#' names(flatten_grafted_simmaps(grafted_two_traits, trait = "elevation"))
#' names(flatten_grafted_simmaps(grafted_two_traits, trait = 1))
#'
#'


flatten_grafted_simmaps <- function (phy_grafted, # Output of the grafting functions: list of maps (phylo or multiPhylo), multiPhylo or phylo
                                     maps = NULL, # Names of the maps to keep. NULL: all
                                     simulations = NULL, # Indices of the simulations to keep. NULL: all
                                     trait = NULL) # Trait(s) to extract, with several traits. NULL: all
{
  ### ---- Check input validity ---- ###
  {
    # (maps, simulations and phy_grafted are checked by flatten_grafted_phylogenies())
    if (!is.null(trait) && (length(trait) == 0 || anyNA(trait) || !(is.numeric(trait) || is.character(trait)) || anyDuplicated(trait) > 0))
    {
      stop("'trait' must be NULL, or a vector of positions or names of traits, without duplicates.")
    }
  }

  ### ---- Select the phylogenies, with their names, in the order of the input ---- ###

  flat <- flatten_grafted_phylogenies(phy_grafted, maps = maps, simulations = simulations, keep_simmap = TRUE)
  if (inherits(flat, "phylo"))
  {
    # A single phylogeny: a list with one element, with the same attributes as for a set of phylogenies
    map <- attr(flat, "map")
    seed <- attr(flat, "seed")
    flat_name <- if (is.null(map)) "sim_1" else map
    table_phylos <- data.frame(name = flat_name, map = if (is.null(map)) NA_character_ else map, simulation = 1L,
                               seed = if (is.null(seed)) NA_integer_ else as.integer(seed), stringsAsFactors = FALSE)
    flat_attr <- list(phylogenies = table_phylos,
                      seeds = if (is.na(table_phylos$seed)) NULL else stats::setNames(table_phylos$seed, flat_name),
                      failed = data.frame(map = character(0), seed = integer(0), reason = character(0), stringsAsFactors = FALSE),
                      failed_maps = data.frame(map = character(0), reason = character(0), stringsAsFactors = FALSE))
    phylos <- stats::setNames(list(flat), flat_name)
  } else {
    flat_attr <- attributes(flat)[c("phylogenies", "seeds", "failed", "failed_maps")]
    phylos <- stats::setNames(unclass(flat)[seq_along(flat)], names(flat))
  }

  ### ---- Extract the simmaps ---- ###

  no_simmap <- vapply(phylos, function (p) is.null(p$simmap), logical(1))
  if (any(no_simmap))
  {
    stop("Some phylogenies have no '$simmap': ", paste(utils::head(names(phylos)[no_simmap], 5), collapse = ", "), if (sum(no_simmap) > 5) ", ..." else "", ".\n",
         "The updated simmaps are only returned if the grafting functions are used with the argument 'simmap' and 'return_simmap = TRUE'.")
  }
  simmaps <- lapply(phylos, function (p) p$simmap)

  # Several traits: the simmap of a phylogeny is a list of simmaps. Check that all phylogenies have the same traits
  several_traits <- !vapply(simmaps, function (s) inherits(s, "simmap"), logical(1))
  if (any(several_traits) && !all(several_traits)) { stop("Some phylogenies have the simmap of a single trait and others the simmaps of several traits.") }
  several_traits <- any(several_traits)
  if (several_traits)
  {
    if (length(unique(lapply(simmaps, length))) > 1 || length(unique(lapply(simmaps, names))) > 1) { stop("The phylogenies do not have the same traits in their '$simmap'.") }
    # Names of the traits (positions if the simmaps are not named)
    trait_names <- names(simmaps[[1]])
    if (is.null(trait_names) || anyNA(trait_names) || any(trait_names == "")) { trait_names <- paste0("trait_", seq_along(simmaps[[1]])) }
    # Select the traits: names or positions
    selected <- seq_along(trait_names)
    if (!is.null(trait))
    {
      selected <- if (is.character(trait)) match(trait, trait_names) else trait
      if (anyNA(selected) || any(selected != round(selected)) || any(selected < 1) || any(selected > length(trait_names)))
      {
        stop("'trait' must be positions or names of the traits available: ", paste(trait_names, collapse = ", "), ".")
      }
      selected <- as.integer(selected)
    }
    # One list of simmaps per trait, each as for a single trait
    per_trait <- lapply(selected, function (i)
    {
      structure(lapply(simmaps, function (s) s[[i]]), phylogenies = flat_attr$phylogenies, seeds = flat_attr$seeds, failed = flat_attr$failed, failed_maps = flat_attr$failed_maps)
    })
    names(per_trait) <- trait_names[selected]
  }

  # A single trait has no name: trait can only be NULL or its position
  if (!several_traits && !is.null(trait) && !((is.numeric(trait) && length(trait) == 1 && trait == 1) || (is.character(trait) && length(trait) == 1 && trait == "trait_1")))
  {
    stop("'trait' does not match the simmaps: the phylogenies were grafted with the map of a single trait ",
         "(their '$simmap' is a single simmap, without a trait name), so 'trait' must be NULL or 1 (its position), not ",
         if (is.character(trait)) paste0("\"", paste(trait, collapse = "\", \""), "\"") else paste(trait, collapse = ", "), ".\n",
         "Use 'trait = NULL' (default) to extract the simmaps. 'trait' is used to select among the traits when the phylogenies were grafted with the maps of several traits.")
  }

  # Check that the simmaps match the phylogenies (e.g., tips not removed after the grafting)
  mismatch <- vapply(seq_along(phylos), function (j)
  {
    s <- phylos[[j]]$simmap
    candidates <- if (inherits(s, "simmap")) list(s) else s
    !all(vapply(candidates, function (x) identical(x$edge, phylos[[j]]$edge), logical(1)))
  }, logical(1))
  if (any(mismatch))
  {
    warning("The '$simmap' of some phylogenies does not match the phylogeny (edges differ, e.g., if tips were removed after the grafting): ",
            paste(utils::head(names(phylos)[mismatch], 5), collapse = ", "), if (sum(mismatch) > 5) ", ..." else "", ".", call. = FALSE)
  }

  ### ---- Build the output ---- ###

  if (several_traits)
  {
    # A list with one element per trait, each a list of simmaps (with the attributes), and the attributes at the top level too
    return(structure(per_trait, phylogenies = flat_attr$phylogenies, seeds = flat_attr$seeds, failed = flat_attr$failed, failed_maps = flat_attr$failed_maps))
  }
  structure(simmaps, phylogenies = flat_attr$phylogenies, seeds = flat_attr$seeds, failed = flat_attr$failed, failed_maps = flat_attr$failed_maps)
}
