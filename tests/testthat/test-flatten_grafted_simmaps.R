
##### Test suite for flatten_grafted_simmaps() #####

####################################
#       Author: Maël Doré          #
#  Contact: mael.dore@gmail.com    #
####################################


## Create toy set for tests
fsim_missing_taxa <- function (toy)
{
  list(Taxon_name = c("X1", "X2", "X3", "X4", "X5"),
       Target_clade = list(X1 = toy$A, X2 = toy$A, X3 = toy$B, X4 = toy$C, X5 = toy$s),
       Excluded_subclades = list(X1 = list(toy$B), X2 = NULL, X3 = NULL, X4 = NULL, X5 = NULL))
}
fsim_graft <- function (toy, ..., names = c("hyp_a", "hyp_b", "hyp_c"), n_maps = 3)
{
  maps <- lapply(seq_len(n_maps), function (k) make_toy_simmap(toy$phy, seed = k))
  names(maps) <- if (is.null(names)) NULL else names[seq_len(n_maps)]
  maps <- structure(maps, class = c("multiSimmap", "multiPhylo"))
  suppressWarnings(graft_missing_taxa(toy$phy, fsim_missing_taxa(toy), simmap = maps,
                                      allowed_states = c("A", "B", "C"), method = "uniform", verbose = FALSE, seed = 4, ...))
}


test_that("flatten_grafted_simmaps() returns the simmaps of the phylogenies, with the names and the order of flatten_grafted_phylogenies()",
{
  toy <- toy_setup()
  out <- fsim_graft(toy, nb_simulations = 2)
  sims <- flatten_grafted_simmaps(out)
  flat <- flatten_grafted_phylogenies(out)
  # A plain list of simmaps (not a multiSimmap)
  expect_type(sims, "list")
  expect_false(inherits(sims, "multiSimmap"))
  expect_length(sims, 6)
  expect_equal(names(sims), names(flat))
  expect_equal(names(sims), c("hyp_a_sim_1", "hyp_a_sim_2", "hyp_b_sim_1", "hyp_b_sim_2", "hyp_c_sim_1", "hyp_c_sim_2"))
  expect_true(all(vapply(sims, inherits, logical(1), what = "simmap")))
  # Each simmap is the one stored in its phylogeny
  for (j in seq_along(sims)) { expect_identical(sims[[j]], flat[[j]]$simmap) }
  expect_identical(sims[[3]], out$hyp_b[[1]]$simmap)
  expect_identical(sims[[6]], out$hyp_c[[2]]$simmap)
  # The simmaps match their phylogenies
  for (j in seq_along(sims)) { expect_identical(sims[[j]]$edge, flat[[j]]$edge) }
  # Same attributes as the flat phylogenies
  expect_identical(attr(sims, "phylogenies"), attr(flat, "phylogenies"))
  expect_identical(attr(sims, "seeds"), attr(flat, "seeds"))
  expect_identical(attr(sims, "failed"), attr(flat, "failed"))
  expect_identical(attr(sims, "failed_maps"), attr(flat, "failed_maps"))
})

test_that("flatten_grafted_simmaps() works with one simulation per map (names of the maps), a multiPhylo and a single phylogeny",
{
  toy <- toy_setup()
  out <- fsim_graft(toy)
  sims <- flatten_grafted_simmaps(out)
  expect_equal(names(sims), c("hyp_a", "hyp_b", "hyp_c"))
  expect_identical(sims$hyp_c, out$hyp_c$simmap)
  # Default names of the maps
  expect_equal(names(flatten_grafted_simmaps(fsim_graft(toy, names = NULL))), c("map_1", "map_2", "map_3"))

  # A multiPhylo (several simulations, without a multiSimmap)
  multi <- suppressWarnings(graft_missing_taxa(toy$phy, fsim_missing_taxa(toy), simmap = make_toy_simmap(toy$phy, seed = 1), allowed_states = c("A", "B", "C"),
                                               method = "uniform", nb_simulations = 3, verbose = FALSE, seed = 4))
  sims_multi <- flatten_grafted_simmaps(multi)
  expect_equal(names(sims_multi), c("sim_1", "sim_2", "sim_3"))
  expect_identical(sims_multi[[2]], multi[[2]]$simmap)
  expect_equal(attr(sims_multi, "phylogenies")$simulation, 1:3)

  # A single phylogeny: a list of one simmap
  single <- out$hyp_b
  sims_single <- flatten_grafted_simmaps(single)
  expect_type(sims_single, "list")
  expect_length(sims_single, 1)
  expect_equal(names(sims_single), "hyp_b")
  expect_identical(sims_single[[1]], single$simmap)
  expect_equal(attr(sims_single, "phylogenies")$map, "hyp_b")
  expect_equal(attr(sims_single, "phylogenies")$seed, as.integer(attr(single, "seed")))
})

test_that("flatten_grafted_simmaps() subsets the maps and the simulations as flatten_grafted_phylogenies()",
{
  toy <- toy_setup()
  out <- fsim_graft(toy, nb_simulations = 2)
  sims <- flatten_grafted_simmaps(out, maps = c("hyp_a", "hyp_c"), simulations = 2)
  expect_equal(names(sims), c("hyp_a_sim_2", "hyp_c_sim_2"))
  expect_identical(sims$hyp_c_sim_2, out$hyp_c[[2]]$simmap)
  expect_identical(attr(sims, "phylogenies"), attr(flatten_grafted_phylogenies(out, maps = c("hyp_a", "hyp_c"), simulations = 2), "phylogenies"))
  expect_equal(names(flatten_grafted_simmaps(out, simulations = 1)), c("hyp_a_sim_1", "hyp_b_sim_1", "hyp_c_sim_1"))
  # Errors of the selection come from flatten_grafted_phylogenies()
  expect_error(flatten_grafted_simmaps(out, maps = "hyp_z"), "not found: hyp_z")
  expect_error(flatten_grafted_simmaps(out, simulations = 5), "No phylogeny left")
  expect_error(flatten_grafted_simmaps(out, simulations = 0), "positive integers")
})

test_that("flatten_grafted_simmaps() stops if the phylogenies have no simmap, and warns if a simmap does not match its phylogeny",
{
  toy <- toy_setup()
  out <- fsim_graft(toy, nb_simulations = 2)
  # No simmap with return_simmap = FALSE
  no_simmap <- suppressWarnings(graft_missing_taxa(toy$phy, fsim_missing_taxa(toy), simmap = make_toy_simmap(toy$phy, seed = 1), allowed_states = c("A", "B", "C"),
                                                   method = "uniform", return_simmap = FALSE, verbose = FALSE, seed = 4))
  expect_error(flatten_grafted_simmaps(no_simmap), "no '\\$simmap'.*return_simmap = TRUE")
  # Simmaps removed with flatten_grafted_phylogenies()
  expect_error(flatten_grafted_simmaps(flatten_grafted_phylogenies(out, keep_simmap = FALSE)), "no '\\$simmap'")
  # Only some phylogenies without simmap
  partial <- out
  partial$hyp_b[[2]]$simmap <- NULL
  expect_error(flatten_grafted_simmaps(partial), "hyp_b_sim_2")
  expect_length(flatten_grafted_simmaps(partial, maps = c("hyp_a", "hyp_c")), 4)
  # A simmap that does not match its phylogeny
  mismatch <- out
  mismatch$hyp_a[[1]] <- ape::drop.tip(mismatch$hyp_a[[1]], "t1")
  expect_warning(flatten_grafted_simmaps(mismatch), "does not match")
  # Not a set of phylogenies
  expect_error(flatten_grafted_simmaps(list(1, 2)), "must be a phylogeny")
  # Invalid trait
  expect_error(flatten_grafted_simmaps(out, trait = c(1, 1)), "'trait' must be NULL")
  expect_error(flatten_grafted_simmaps(out, trait = NA), "'trait' must be NULL")
  expect_error(flatten_grafted_simmaps(out, trait = TRUE), "'trait' must be NULL")
})

test_that("flatten_grafted_simmaps() returns one list of simmaps per trait when several traits were used, and selects the traits",
{
  data(toy_backbone); data(toy_simmap); data(toy_simmap_elevation)
  data(toy_missing_taxa_list_with_two_traits)
  graft_two <- function (seed) suppressWarnings(graft_missing_taxa(toy_backbone, toy_missing_taxa_list_with_two_traits,
                                                                   simmap = list(color = toy_simmap, elevation = toy_simmap_elevation),
                                                                   allowed_states = list(c("blue", "green"), NULL),
                                                                   nb_simulations = 2, verbose = FALSE, seed = seed))
  # Two sets of two phylogenies, each with one simmap per trait, in a list of maps
  out <- list(map_1 = graft_two(1), map_2 = graft_two(2))
  # Named as the output of a grafting with a multiSimmap: "<map>_sim_<k>"
  for (m in names(out)) { names(out[[m]]) <- paste0(m, "_sim_", seq_along(out[[m]])) }
  expect_equal(names(out$map_1[[1]]$simmap), c("color", "elevation"))
  # A third trait, to select two traits out of three
  for (m in names(out)) { for (j in seq_along(out[[m]])) { out[[m]][[j]]$simmap$size <- out[[m]][[j]]$simmap$color } }
  phylo_names <- c("map_1_sim_1", "map_1_sim_2", "map_2_sim_1", "map_2_sim_2")

  # All the traits by default: a list with one element per trait, each a list of simmaps named after the phylogenies
  sims <- flatten_grafted_simmaps(out)
  expect_equal(names(sims), c("color", "elevation", "size"))
  for (tr in names(sims))
  {
    expect_type(sims[[tr]], "list")
    expect_equal(names(sims[[tr]]), phylo_names)
    expect_true(all(vapply(sims[[tr]], inherits, logical(1), what = "simmap")))
  }
  expect_identical(sims$elevation$map_2_sim_2, out$map_2[[2]]$simmap$elevation)
  expect_identical(sims$color$map_1_sim_1, out$map_1[[1]]$simmap$color)
  # The simmaps of a trait have the format of a single trait, with the attributes of the flat phylogenies
  flat <- flatten_grafted_phylogenies(out)
  for (tr in names(sims))
  {
    expect_identical(attr(sims[[tr]], "phylogenies"), attr(flat, "phylogenies"))
    expect_identical(attr(sims[[tr]], "seeds"), attr(flat, "seeds"))
    expect_identical(attr(sims[[tr]], "failed"), attr(flat, "failed"))
  }
  expect_identical(attr(sims, "phylogenies"), attr(flat, "phylogenies"))

  # Two traits out of three, by names or positions, in the order given
  two <- flatten_grafted_simmaps(out, trait = c("size", "color"))
  expect_equal(names(two), c("size", "color"))
  expect_identical(two$color, sims$color)
  expect_identical(flatten_grafted_simmaps(out, trait = c(3, 2)), flatten_grafted_simmaps(out, trait = c("size", "elevation")))
  expect_equal(names(flatten_grafted_simmaps(out, trait = 1:2)), c("color", "elevation"))
  # A single trait selected: still a list with one element named after the trait
  one <- flatten_grafted_simmaps(out, trait = "elevation")
  expect_equal(names(one), "elevation")
  expect_equal(names(one$elevation), phylo_names)
  expect_identical(flatten_grafted_simmaps(out, trait = 2), one)
  # Selection of the maps and simulations with the traits
  expect_equal(names(flatten_grafted_simmaps(out, maps = "map_2", trait = c("color", "elevation"))$color), c("map_2_sim_1", "map_2_sim_2"))
  expect_equal(names(flatten_grafted_simmaps(out, simulations = 1, trait = "size")$size), c("map_1_sim_1", "map_2_sim_1"))

  # Invalid traits
  expect_error(flatten_grafted_simmaps(out, trait = "weight"), "positions or names of the traits available: color, elevation, size")
  expect_error(flatten_grafted_simmaps(out, trait = c("color", "weight")), "traits available")
  expect_error(flatten_grafted_simmaps(out, trait = 4), "traits available")
  expect_error(flatten_grafted_simmaps(out, trait = 0), "traits available")
  expect_error(flatten_grafted_simmaps(out, trait = 1.5), "traits available")
  expect_error(flatten_grafted_simmaps(out, trait = c("color", "color")), "without duplicates")
  expect_error(flatten_grafted_simmaps(out, trait = c(1, 1)), "without duplicates")
  expect_error(flatten_grafted_simmaps(out, trait = NA), "'trait' must be NULL")
  expect_error(flatten_grafted_simmaps(out, trait = character(0)), "'trait' must be NULL")
  expect_error(flatten_grafted_simmaps(out, trait = TRUE), "'trait' must be NULL")

  # Traits without names: "trait_<i>"
  unnamed <- out
  for (m in names(unnamed)) { for (j in seq_along(unnamed[[m]])) { names(unnamed[[m]][[j]]$simmap) <- NULL } }
  expect_equal(names(flatten_grafted_simmaps(unnamed)), c("trait_1", "trait_2", "trait_3"))
  expect_equal(names(flatten_grafted_simmaps(unnamed, trait = 2:3)), c("trait_2", "trait_3"))
  expect_equal(names(flatten_grafted_simmaps(unnamed, trait = "trait_3")), "trait_3")

  # Phylogenies with different traits
  different <- out
  different$map_2[[2]]$simmap$size <- NULL
  expect_error(flatten_grafted_simmaps(different), "do not have the same traits")

})

test_that("flatten_grafted_simmaps() accepts only NULL or the position 1 as trait for the map of a single trait, and stops with an informative error otherwise",
{
  toy <- toy_setup()
  out <- fsim_graft(toy)
  reference <- flatten_grafted_simmaps(out)
  # NULL, the position 1 and "trait_1" (the name of an unnamed trait) are accepted
  expect_identical(flatten_grafted_simmaps(out, trait = 1), reference)
  expect_identical(flatten_grafted_simmaps(out, trait = 1L), reference)
  expect_identical(flatten_grafted_simmaps(out, trait = "trait_1"), reference)
  # Other traits do not match: the error explains why
  expect_error(flatten_grafted_simmaps(out, trait = 2), "does not match the simmaps.*single trait.*NULL or 1.*not 2")
  expect_error(flatten_grafted_simmaps(out, trait = "color"), "does not match the simmaps.*single trait.*not \"color\"")
  expect_error(flatten_grafted_simmaps(out, trait = c("a", "b")), "does not match the simmaps.*not \"a\", \"b\"")
  expect_error(flatten_grafted_simmaps(out, trait = c(1, 2)), "does not match the simmaps.*not 1, 2")
  expect_error(flatten_grafted_simmaps(out, trait = 0), "does not match the simmaps")
  expect_error(flatten_grafted_simmaps(out, trait = 1.5), "does not match the simmaps")
  # Also for a single phylogeny
  expect_error(flatten_grafted_simmaps(out$hyp_a, trait = "color"), "does not match the simmaps")
  expect_error(flatten_grafted_simmaps(out, trait = 1:2), "does not match the simmaps")
  # Invalid values are still reported by the general check
  expect_error(flatten_grafted_simmaps(out, trait = NA), "'trait' must be NULL")
  expect_error(flatten_grafted_simmaps(out, trait = c(1, 1)), "without duplicates")
})

test_that("flatten_grafted_simmaps() works with the grafting of missing clades",
{
  toy <- toy_setup()
  maps <- structure(lapply(1:2, function (k) make_toy_simmap(toy$phy, seed = k)), class = c("multiSimmap", "multiPhylo"))
  mcl <- list(Taxon_name = c("M1", "M2", "M3", "M4"), Sister_clade = list(M1 = toy$B, M2 = toy$B, M3 = toy$C, M4 = toy$s))
  out <- suppressWarnings(graft_missing_clades(toy$phy, mcl, simmap = maps, allowed_states = c("A", "B", "C"),
                                               nb_simulations = 2, verbose = FALSE, seed = 3))
  sims <- flatten_grafted_simmaps(out)
  expect_equal(names(sims), c("map_1_sim_1", "map_1_sim_2", "map_2_sim_1", "map_2_sim_2"))
  expect_true(all(vapply(sims, inherits, logical(1), what = "simmap")))
  expect_identical(sims$map_2_sim_1, out$map_2[[1]]$simmap)
}
)
