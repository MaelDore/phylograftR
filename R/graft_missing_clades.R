##### Function to graft missing clades #####

####################################
#       Author: Maël Doré          #
#  Contact: mael.dore@gmail.com    #
####################################


#' @title Graft missing clades on a time-calibrated phylogeny
#'
#' @description This function grafts missing taxa onto an ultrametric, time-calibrated backbone phylogeny as clades sister to clades of the backbone.
#'   Missing taxa sharing the same sister clade are **grafted together as one missing clade**, on the stem branch of their sister clade.
#'
#'   The divergence time of the missing clade is drawn from a birth-death model fitted on the sister clade,
#'   and the missing clade is grown under the same model, conditioned on its number of taxa and its stem age.
#'
#' @param phy An object of class `"phylo"`. The backbone phylogeny on which taxa are grafted.
#'   It must be rooted, binary (no polytomies) and ultrametric (i.e., be time-calibrated).
#'   It can be the output of a previous grafting: the grafted tips then accumulate (see 'Successive graftings').
#' @param missing_taxa_list A list with the information on the taxa to graft. **Every item provided must be named after `$Taxon_name`.** Items:
#'   * `$Taxon_name`: Character vector of the names of the taxa to graft. **Names must be unique and absent from `phy$tip.label`.**
#'   * `$Sister_clade`: List (named after `$Taxon_name`) of character vectors. For each taxon, the tip labels defining the **sister clade**, i.e., the clade of the backbone
#'     that is sister to the missing clade. **Taxa with the same sister clade are grafted together as one missing clade.**
#'     A pair of tips defines the clade as their MRCA node. A single tip defines the "clade" as the terminal branch of this tip.
#'     **Clades must be defined by tips: node IDs are not accepted** (the function stops, and lists some of them).
#'     Use [`phylograftR::convert_nodes_to_tips()`][convert_nodes_to_tips] to convert node IDs into pairs of tips.
#'   * `$Sister_clade_name`: (Optional) Character vector (named after `$Taxon_name`) of the names of the sister clades (`NA` if a clade has no name).
#'     **Taxa sharing the same sister clade must have the same name.** The names are not used for the grafting, but, if `total_richness_per_clades` is provided,
#'     they are checked against its `$Sister_clade_name` (a clade must have the same name in both objects).
#'   * `$allowed_states`: (Optional) List (named after `$Taxon_name`) of character vectors. For each taxon, the states of the `simmap` in which its missing clade
#'     can be grafted on the stem branch of its sister clade. It **overrides the global argument** `allowed_states` for this taxon. `NULL` or `NA` use the global argument.
#'     Only used with a `simmap`. Taxa with the same sister clade are grafted together as one missing clade, so **they must have the same allowed states**
#'     (the function stops otherwise, and lists the clades concerned).
#'     With the maps of several traits, each element is a list with the states of each trait (`NULL`: no taxon-level value for the trait), e.g.,
#'     `list(M1 = list(c("blue", "green"), "high"), M2 = list(NULL, "low"))` (see 'Several traits' in Details section).
#' @param min_tips Integer. Minimum number of tips of the clade used to fit the birth-death model.
#'   If the sister clade has fewer tips, the smallest enclosing clade with at least `min_tips` tips is used instead. **Must be at least 3.** Default is `5`.
#' @param return_BD_model_summary Logical. Whether to report the birth-death models fitted during the grafting.
#'   If `TRUE`, each grafted phylogeny has the attribute `"BD_model_summary"`: a data.frame with one row per model (i.e., per missing clade),
#'   summarizing diversification rates and sampling fraction.
#'   It can be extracted a posteriori with [`phylograftR::extract_BD_model_summary()`][extract_BD_model_summary]. Default is `FALSE`.
#' @param total_richness_per_clades (Optional) List with the total number of species of the clades, to account for species that are neither in the backbone
#'   nor in `missing_taxa_list` (i.e., unsampled species) when fitting the birth-death models. Items:
#'   * `$Sister_clade`: List of character vectors of tips, defining clades as in `missing_taxa_list$Sister_clade`.
#'     **Node IDs are not accepted**: convert them with [`phylograftR::convert_nodes_to_tips()`][convert_nodes_to_tips] in the same call as `missing_taxa_list`,
#'     so the tips of the clades match between both objects.
#'     The easiest way to obtain this list is to build it from a table of clades with [`phylograftR::build_total_richness_per_clades()`][build_total_richness_per_clades]
#'     or [`phylograftR::import_total_richness_per_clades()`][import_total_richness_per_clades]: the clades can be written with names, tips or node IDs,
#'     they are matched with the clades of `missing_taxa_list`, and the richness is checked against all the taxa to graft.
#'     **It must cover all the unique sister clades of `missing_taxa_list`.** It can include other clades, e.g., enclosing clades.
#'   * `$Sister_clade_name`: (Optional) Character vector of the names of the clades, same length as `$Sister_clade` (`NA` if a clade has no name).
#'     The names must be unique. If `missing_taxa_list$Sister_clade_name` is provided, **a clade must have the same name in both objects** (the function stops otherwise).
#'     They are not used for the grafting, but they are reported by [`phylograftR::extract_sampling_info()`][extract_sampling_info].
#'   * `$total_richness`: Vector of positive integers, same length as `$Sister_clade`. Total number of species of each clade,
#'     i.e., backbone species, missing species nested within the clade, and unsampled species. Use `NA` if unknown: the unsampled species
#'     are then assumed to be those of the clades with an informed total richness nested within the clade (none if there are no such clades).
#'
#'   With `NULL` (default), missing species to graft and backbone species are assumed to cover all species in the focal group (no unsampled species).
#'   If the list is provided with only `NA` in `$total_richness`, the fits are identical (no unsampled species in any clade, `total_richness` = backbone + missing species).
#'
#'   To obtain a posteriori the species richness and the effective sampling fraction of the clades in each grafted phylogeny,
#'   use [`phylograftR::extract_sampling_info()`][extract_sampling_info] on the output, with the same `total_richness_per_clades`.
#'
#'   See 'Sampling fraction and unsampled species' in Details section.
#' @param simmap (Optional) A stochastic character map of the backbone, of class `"simmap"` (e.g., from `phytools::make.simmap()` or `phytools::sim.history()`),
#'   or a set of maps of the same trait, of class `"multiSimmap"` (e.g., from `phytools::make.simmap(nsim = 10)`), used as alternative hypotheses of the evolution of a species attribute
#'   (e.g., a trait or a range) with discrete states along the branches of `phy`.
#'
#'   Alternatively, you can provide a list of `"simmap"` and/or `"multiSimmap"` objects, one per trait, that contains the maps of several traits used together as constraints
#'   All maps must have the same tips, topology and branch lengths as `phy`.
#'   With a `simmap`, the missing clades can only be grafted on the parts of the stem branches
#'   of their sister clades that are in their allowed states (see `allowed_states`), and each missing clade inherits the state(s) of the point of the stem branch
#'   where it is grafted, along all its branches, so the states can be followed alongside the phylogeny.
#'
#'   See 'Species attributes', 'Multiple stochastic maps' and 'Several traits' in Details section. Default is `NULL` (no restriction for grafting based on states).
#' @param allowed_states Character vector. The states of `simmap` in which grafting is allowed. This is the default for all taxa:
#'   taxa with a value in `missing_taxa_list$allowed_states` use this specific value instead. States are matched exactly with the states of the `simmap`, unless `treat_states_as_ranges = TRUE`.
#'   Taxa with no allowed states (neither a global nor a taxon-level value) can be grafted in all the states of the `simmap`.
#'   The function stops if some states are not in the `simmap`, or if `allowed_states` is provided without a `simmap`.
#'   With `treat_states_as_ranges = TRUE`, a range that is not a state of the `simmap` is accepted if it is contained in some of them (e.g., `"A"` can be allowed if `"AB"` is found on the `simmap`).
#'
#'   With the maps of several traits (a list in `simmap`), you must provide a list with one element per trait, in the order of the traits or named after them.
#'   In each element, the states allowed for each trait are named, with `NULL` for no restriction on a trait, e.g., `list(c("blue", "green"), NULL, "high")`
#'   (see 'Several traits' in Details section).
#'   Default is `NULL` (all states allowed).
#' @param treat_states_as_ranges Logical. Only used with a `simmap`. Whether the states of the `simmap` are biogeographic ranges to be treated as sets of areas, rather than as unrelated states.
#'   Ranges must be coded as in `BioGeoBEARS`: one capital letter per area, and the letters of a multi-area range in alphabetical order (e.g., `"A"`, `"AB"`, `"ABC"`).
#'   If `TRUE`, an allowed range enables grafting on branch pieces in any range that contains it: `"A"` can be grafted on `"A"`, `"AB"` and `"ABC"`,
#'   whereas `"AB"` can be grafted on `"AB"` and `"ABC"` but not `"A"`.
#'
#'   If stochastic maps of several traits are provided (a list in `simmap`), you must provide a logical vector with one value per trait,
#'   with at most one `TRUE` to define the trait treated as biogeographic ranges, the other traits being matched exactly.
#'   The vector is positional (e.g., `c(FALSE, TRUE, FALSE)`: the second trait is the range trait) or named after the traits, in any order (e.g., `c(biogeo = TRUE, color = FALSE, elevation = FALSE)`).
#'   A single `FALSE` is accepted with several traits (no range trait), but a single `TRUE` stops.
#'
#'   See 'Biogeographic ranges as states' and 'Several traits' in Details section. Default is `FALSE` (states are matched exactly).
#' @param return_simmap Logical. Only used with a `simmap`, and silently ignored without it. Whether to add the updated `simmap` to the output, in `$simmap` (see 'Value').
#'   Default is `TRUE`.
#' @param min_valid_fraction Numeric between 0 and 1. Only used with a `simmap`. Threshold of the fraction of the time window of the divergence time of a missing clade
#'   (the stem branch of its sister clade) that is in its allowed states. A warning lists the missing clades below the threshold for inspection,
#'   as their divergence times are concentrated on a small part of the stem branch. The fraction is computed on the backbone, before grafting. Default is `0.1`.
#' @param max_age_redraws Integer. Only used with a `simmap`. Maximum number of times the divergence time of a missing clade can be drawn again when it falls
#'   in a part of the stem branch that is not in an allowed state. The function stops with an informative message if this limit is reached. Default is `1000`.
#' @param seed Integer. Seed used for reproducibility. The seed only applies within the function: the state of the random number generator of the R session
#'   is restored on exit. Set to `NULL` to use the random number generator of the session. Default is `1234`.
#'   With several simulations, it is the master seed: the first simulation uses `seed`, and the seeds of the other simulations are derived from it (see 'Multiple simulations').
#' @param nb_simulations Integer. Number of simulations, i.e., of grafted phylogenies to produce in the same run, from the same backbone and `missing_taxa_list`.
#'   The grafting is stochastic, so ideally downstream analyses should be run on a set of grafted phylogenies rather than on a single one. Default is `1`.
#'   See 'Multiple simulations' in Details section for handling of the output, the seeds and the failures.
#' @param force_simulations Logical. Whether to try new seeds until `nb_simulations` grafted phylogenies are obtained, up to `10 * nb_simulations` attempts
#'   (see 'Multiple simulations' in Details section). If `FALSE`, the simulations that fail are skipped. Default is `FALSE`.
#' @param same_seed_across_maps Logical. Only with a `"multiSimmap"` or list of `"multiSimmap"`s provided as `simmap`. Whether each stochastic map uses **the same seeds** (`TRUE`) or **its own seeds** (`FALSE`). Default is `FALSE`.
#'   With `FALSE`, the seeds of the maps are derived from `seed` (the first map uses `seed`, the other maps use the next seeds of the stream started by `seed`),
#'   and the seeds of the simulations of each map are derived from the seed of the map: the random draws of the grafting (positions and divergence times of the missing lineages) are then independent among the maps,
#'   even with `nb_simulations = 1`, so the differences among the grafted phylogenies reflect both the differences among the maps and the stochasticity of the grafting.
#'   With `TRUE`, the simulation `i` of each map uses the same seed, so the differences among the grafted phylogenies of a same simulation come from the maps only (paired comparison of the maps),
#'   but the grafted phylogenies are not independent replicates of the stochastic process. This introduces pseudo-replication, but it can be meaningful to disentangle the effect of grafting stochasticity from attribute mapping uncertainty.
#'   The seed of each phylogeny is recorded in its attribute `"seed"` in both cases.
#' @param parallel Logical or `NULL`. Whether to run the simulations in parallel, with the packages `future` and `future.apply` (**they must be installed separately from phylograftR**).
#'   Default is `NULL`: the simulations are run in parallel if the user set a `future` plan with several workers beforehand (e.g., `future::plan(future::multisession, workers = 4)`), and sequentially otherwise.
#'   `FALSE` forces a sequential run, even if a plan is set. `TRUE` execute the `future` plan, but stops with an informative error if the packages are not installed or no plan is set.
#'   See 'Parallel computation' in Details section for recommendations on whether parallelization is useful in your case.
#' @param save_temp Logical. Whether to save the grafted phylogenies during the process, to recover from a crash or an interruption of long runs (see 'Temporary saves and resuming' in the Details section).
#'   Each phylogeny (one per simulation and per stochastic map) has its own temporary file. Its progress is saved every `save_temp_every` missing clades, and the phylogeny is always saved once fully grafted. Default is `FALSE`.
#' @param save_temp_every Integer or `NULL`. Frequency of the saves of the progress, in number of missing clades grafted (groups of taxa with the same sister clade). Only used if `save_temp = TRUE`.
#'   Default is `NULL`: save each phylogeny only once fully grafted.
#' @param temp_file_path Character string. Path of the `.rds` file used for the temporary saves. It must end with `.rds` and its directory must exist and be writable.
#'   Default is `NULL`, which saves in `"temp_phy_from_grafting.rds"` in the working directory.
#'   With several simulations and/or several stochastic maps, the path is a template:
#'   the suffixes `"_map_<name>"` (several maps; `"map_"` is not repeated if the name of the map already starts with it, e.g., `"temp_map_1.rds"` for a map named `"map_1"`) and `"_sim_<k>"` (several simulations) are added before `".rds"`, in this order (e.g., `"temp_map_A_sim_2.rds"`).
#'   See 'Temporary saves and resuming' in the Details section.
#' @param clean_temp_files Logical. Whether to delete all the temporary files of the run once it is completed without stopping/crashing. Only used if `save_temp = TRUE`.
#'   If the run crashes or is interrupted, nothing is deleted so it can be resumed. Use `FALSE` to keep the files. Default is `TRUE`.
#' @param resume Logical. Whether to resume an interrupted run from its temporary files, which **must come from a run with the exact same arguments** (see 'Temporary saves and resuming').
#'   Needs `save_temp = TRUE`. Default is `FALSE`.
#' @param ultrametric_tol Numeric. Tolerance used by `ape::is.ultrametric()` for the ultrametricity checks of the backbone and of the final phylogeny.
#'   Default is `.Machine$double.eps^0.5`.
#' @param verbose Logical. Whether to display progress. Messages print every 10 missing clades.
#'   If computation is run in parallel, only a message is printed when each simulation is done. Default is `TRUE`.
#'
#' @return The function returns an object of class `"phylo"`: the backbone phylogeny with the grafted taxa added as new tips.
#'   Backbone branch lengths are untouched, and the grafted phylogeny is ultrametric.
#'
#'   In addition to the standard elements of a `"phylo"` object, the phylogeny has the following elements:
#'   * `grafted_tips` Named logical vector with one value per tip, in the order of `$tip.label`. `TRUE` for grafted tips (including the tips grafted by a previous grafting if `phy` was already grafted). Names are the tip labels.
#'   * `grafted_edges` Named logical vector with one value per branch, in the order of the rows of `$edge`. `TRUE` for grafted branches,
#'     i.e., branches with only grafted taxa descending from them. Names are the IDs of the tipward nodes of the branches (`$edge[, 2]`).
#'     Use them to color the phylogeny on plots (see examples).
#'
#'   **These elements are not updated by functions that modify the phylogeny** (e.g., `ape::drop.tip()`, which removes tips but keeps the other elements as they are,
#'   and `ape::write.tree()`, which removes them). Use [`phylograftR::identify_grafted()`][identify_grafted] to recompute `grafted_tips` and `grafted_edges` on a manipulated phylogeny.
#'
#'   Optional elements can be added to the output based on what optional argument was provided:
#'
#'   * `"BD_model_summary"` (attribute). Only if `return_BD_model_summary = TRUE`. Data.frame with one row per birth-death model fitted (one per missing clade),
#'     summarizing information about the clade used for model fitting, diversification rates, and sampling fraction.
#'     It can be extracted a posteriori with [`phylograftR::extract_BD_model_summary()`][extract_BD_model_summary].
#'   * `simmap` Only if a `simmap` is provided and `return_simmap = TRUE`. The updated stochastic character map of the grafted phylogeny (class `"simmap"`):
#'     the pieces of the branches of the backbone keep their states (cut where taxa were grafted), and every grafted clades is entirely in the state of the point where it was grafted.
#'     With `treat_states_as_ranges = TRUE`, each grafted clade is entirely in the range it inherited (see 'Biogeographic ranges as states' in Details section).
#'     This element can be plotted as any `simmap`, e.g., `plot(grafted_phy$simmap)`, or used to extract the states of the tips with `phytools::getStates(grafted_phy$simmap, type = "tips")`.
#'     It has the same exact topology and branch lengths as the grafted phylogeny.
#'     With the maps of several traits, `$simmap` is a list of such simmaps, one per trait, named after the traits (see 'Several traits' in Details section).
#'
#'   With `nb_simulations > 1`, the function returns an object of class `"multiPhylo"` with one grafted phylogeny per simulation, named `"sim_1"`, `"sim_2"`, ...
#'   Each phylogeny has the elements described above (including `$simmap` if a `simmap` was provided and `return_simmap = TRUE`).
#'   The `"multiPhylo"` object has the attributes `"seeds"` (named vector of the seeds of the phylogenies, to reproduce each of them alone with `nb_simulations = 1`;
#'   `NULL` if `seed = NULL`) and `"failed"` (data.frame with the seed and the reason of the simulations that failed, 0 row if none).
#'
#'   With multiple stochastic maps (i.e., a `"multiSimmap"`) provided as `simmap`, the function returns a list with one element per map (named after the maps):
#'   a phylogeny if `nb_simulations = 1`, a `"multiPhylo"` otherwise (see 'Multiple stochastic maps').
#'   The list has the attribute `"failed_maps"` (data.frame with the `map` and the `reason` of the maps without any simulation, dropped from the output).
#'   The phylogenies have the attributes `"seed"` (their seed, unless `seed = NULL`) and, with several maps, `"map"`, to ensure reproducibility of each simulation.
#'
#' @details
#' ### Stop conditions
#'
#' The function **stops, before any grafting,** if the backbone is not ultrametric, or if a sister clade is the whole tree (it has no stem branch to graft on).
#'
#' ### Grafting process
#'
#' Groups of missing taxa sharing the same sister clade are ordered by the size of the sister clade, so **nested sister clades are processed first**.
#' For each group:
#' 1. A birth-death model is fitted with `phytools::fit.bd()` on the sister clade, or on the smallest enclosing clade with at least `min_tips` tips.
#'    The model is fitted on the crown group of this clade, with the sampling fraction of this crown group (see Sampling fraction and unsampled species).
#' 2. The divergence time of the missing clade is drawn on the stem branch of the sister clade with `TreeSim::corsim()`:
#'    between the crown age of the sister clade and its stem age (or between the present and the stem age for a single-tip sister clade).
#' 3. A single missing taxon is grafted as a new tip at this divergence time. For several taxa, a missing clade is grown with `TreeSim::sim.bd.taxa.age()`
#'    under the fitted model, conditioned on the number of taxa and on its stem age (the drawn divergence time), and grafted on the stem branch of the sister clade.
#'
#' Unlike [`graft_missing_taxa()`][graft_missing_taxa], this function has no `"uniform"` method: **a birth-death model is always required**.
#' It is needed to **generate the subtree of the missing clade** under a diversification process. The model is fitted on the sister clade (or its enclosing clade),
#' and used to produce the subtree to be grafted, conditioned on the number of taxa and its divergence time.
#' Additionally, the fitted model is used to draw the divergence time of the missing clade on the stem branch of its sister clade.
#'
#' ### Enclosing clades
#'
#' When a sister clade contains fewer tips than `min_tips`, an alternative higher clade is selected to fit the birth-death model.
#' This 'enclosing clade' is identified by walking rootward the tree node by node, starting from the sister clade, until a clade meets the `min_tips` condition.
#' This ensures that the diversification dynamics modeled are based on enough tips to be relevant, while being closely associated with the sister clade.
#'
#' ### Sampling fraction
#'
#' The birth-death model is fitted on the crown group of the sister clade or its enclosing clade, so the sampling fraction is:
#' `n_present / (n_present + n_pending + n_unsampled)`, with `n_present` the tips of the fitted clade in the current tree
#' (backbone tips and taxa already grafted, so missing clades grafted in nested sister clades processed earlier are not missing anymore),
#' `n_pending` the taxa of `missing_taxa_list` still to graft whose sister clade is strictly nested within the fitted clade,
#' and `n_unsampled` the unsampled species derived from `total_richness_per_clades` (0 without it).
#'
#' Taxa that are sister to the fitted clade itself are outside of its crown group, so they are not counted:
#' when the sister clade itself is fitted (i.e. have at least `min_tips` tips) and nothing is pending nor unsampled within it, the sampling fraction is 1.
#' When an enclosing clade is fitted, the taxa to graft on the sister clade (nested in the enclosing clade) are counted.
#' The divergence time of each missing clade is still drawn with `TreeSim::corsim(missing = 1)`: unsampled species only influence the fitted rates,
#' they do not take a branch.
#'
#' ### Unsampled species
#'
#' For a focal clade with a `total_richness` value provided: `nb_unsampled = total_richness - nb_backbone - nb_missing`, with `nb_missing` the number of taxa to graft
#' as missing clades within the focal clade (because their sister clade is nested within the focal clade), therefore to be included in this focal clade during grafting.
#' For a clade with no `total_richness` value (`NA`, or enclosing a sister clade without being listed), `nb_unsampled` is the sum of `nb_unsampled` over the largest clades nested within it with a `total_richness` value provided.
#' If there is none, `nb_unsampled = 0`. The rationale is that even if `nb_unsampled` cannot be derived from its `total_richness`
#' (as it is not provided for this clade), it has to at least account for the `nb_unsampled` species that have being identified in its own nested clades.
#'
#' If `total_richness_per_clades = NULL`, `nb_unsampled = 0`: the clades have no unsampled species (the same as providing only `NA` in `$total_richness`).
#'
#' **Each missing clade is grafted on the stem branch of its sister clade in all the grafted phylogenies: only the divergence times vary among simulations and maps.**
#' The species present in each listed sister clade, and the resulting sampling fractions for downstream analyses, are therefore the same in all the grafted phylogenies.
#' Use [`phylograftR::extract_sampling_info()`][extract_sampling_info] to extract them a posteriori.
#'
#' The function stops, before any grafting, if `total_richness_per_clades` does not cover all the sister clades,
#' if a `total_richness` provided is lower than the number of backbone species plus missing species of the clade,
#' or if a clade has fewer unsampled species than the sum of the clades with an informed `total_richness` nested within it.
#'
#' ### Species attributes: allowed states of a simmap
#'
#' A `simmap` describes the states of a discrete attribute (e.g., a trait or a range) along the branches of the backbone: each branch is cut in pieces, each piece being in one state.
#' Missing clades are grafted on the stem branch of a clade of the backbone, and the function assumes that the user considers this stem branch a valid place for them.
#' **Restricting the grafting to some states of the stem branch is therefore only useful when the user has a strong hypothesis about a change of state
#' along the stem branch that should affect where the missing clade can be grafted. For most uses, the `simmap` is not needed.**
#'
#' For example, in biogeography: a stem fossil is found in range A, and the sister clade is in range A, while the missing clade is in range B.
#' If the shift from range B to range A on the stem branch of the sister clade is estimated to have occurred before the age of the fossil,
#' the missing clade can be restricted to the part of the stem branch before the shift, with `allowed_states = "B"`.
#'
#' With a `simmap`, **a missing clade is only grafted on the pieces of the stem branch of its sister clade that are in its allowed states**
#' (`missing_taxa_list$allowed_states` of its taxa if provided, otherwise the global argument `allowed_states`).
#' The divergence time of the missing clade is drawn with `TreeSim::corsim()` as without a `simmap`: if it falls in a part of the stem branch that is not in an allowed state,
#' it is drawn again, up to `max_age_redraws` times.
#'
#' The `simmap` can also be provided so that the states are updated alongside the phylogeny: **the whole missing clade (all its taxa and branches)
#' inherits the state of the point of the stem branch where it is grafted.** The updated `simmap` is returned in `$simmap`, if `return_simmap = TRUE`).
#' The allowed states are not required: without any allowed states, all the states are allowed, grafting is not restricted by the states,
#' but the simmap will be updated, assuming grafted clades inherit the state of the point where they are grafted.
#'
#' The function stops, before any grafting, if the taxa of a same missing clade have different allowed states, or if the stem branch of a sister clade has no piece in the allowed states
#' (the clades are listed), and warns about the missing clades with a small share of their stem branch in allowed states (see `min_valid_fraction`).
#'
#' **Cautions for interpretation: risks of circularity.**
#'
#' Constraining the grafting by a trait that will then be analyzed (e.g., the association of the trait with diversification) may bias the results towards the constraint.
#' The grafted taxa are placed only where the trait allows it, so they are in the allowed states by construction. This can create or inflate an association between the trait and the diversification dynamics,
#' affect the rates of transitions between states, or inflate the phylogenetic signal of the trait. It also reduces the uncertainty about the state of the grafted clades since they always inherit a unique state.
#' It is recommended to acknowledge these potential biases when interpreting such analyses.
#'
#' To limit the risk of circularity, multiple approaches are possible:
#' * constrain the grafting by traits that are not the object of downstream analysis;
#' * compare the results with and without the constraint (or on the backbone only);
#' * keep the constraint as loose as the information allows (e.g., allowed states that include neighboring states);
#' * use several maps and simulations to propagate the uncertainty in ancestral state estimates.
#'
#' ### Biogeographic ranges as states
#'
#' With `treat_states_as_ranges = TRUE`, the states of the `simmap` are biogeographic ranges, coded as in `BioGeoBEARS`
#' (one capital letter per area, and the letters of a multi-area range in alphabetical order, e.g., `"AB"`),
#' and the allowed states are the ranges a missing clade can have.
#'
#' **An allowed range matches a state of the `simmap` if it is contained in it**: a missing clade allowed in `"A"` can be grafted on the parts of the stem branch in `"A"`, `"AB"` or `"ABC"`,
#' whereas a missing clade allowed in `"AB"` only can be grafted on the parts of the stem branch in `"AB"` or `"ABC"`.
#'
#' When multiple allowed states are provided, the inherited range is drawn randomly from the allowed ranges enclosed within the range of the stem branch piece where it is grafted.
#' When grafting on an edge with a larger range than the inherited range (e.g., `"A"` on `"AB"`), this results in a subset sympatric speciation event such as (AB) -> (AB), (A).
#' In the returned `simmap`, the branches of the grafted clades are in their inherited range, whereas the stem branch it is grafted on continues in its own range.
#'
#' ### Multiple simulations
#'
#' With `nb_simulations > 1`, the grafting is simulated `nb_simulations` times from the same backbone and the same `missing_taxa_list`.
#' Each simulation starts again from the backbone: the birth-death models are fitted on the tree of the simulation (they depend on the taxa already grafted),
#' and the simulations do not share anything but the inputs. The phylogenies are returned in a `"multiPhylo"` object (a single `"phylo"` if `nb_simulations = 1`),
#' and the memory used grows with the number of simulations.
#'
#' **The first simulation uses `seed`**, so it is the same phylogeny as a run with `nb_simulations = 1` and the same `seed`.
#' The seeds of the other simulations are drawn from a stream started by `seed`, and returned in the attribute `"seeds"`:
#' a simulation can be reproduced alone with its seed, and the first simulations of a longer run are the same as the ones of a shorter run.
#' With `seed = NULL`, the simulations follow the random number generator of the session.
#'
#' A failure that is specific to a simulation, because of the random draws (no usable divergence age or time after `max_age_redraws` redraws), skips this simulation with a warning:
#' the name of a phylogeny keeps the index of its simulation (e.g., `"sim_3"` is missing if the third simulation failed). The function reports the number of phylogenies obtained
#' if it differs from `nb_simulations`, and stops if no simulation succeeded.
#' With `force_simulations = TRUE`, new seeds are tried until `nb_simulations` phylogenies are obtained (up to `10 * nb_simulations` attempts):
#' the phylogenies are then named `"sim_1"` to `"sim_N"` without gaps, and the seeds of the failed attempts are in the attribute `"failed"`.
#' Any other error (invalid inputs, no branch available for a taxon, ...) concerns all the simulations and stops the whole run.
#'
#' With `save_temp = TRUE`, each simulation saves its own temporary file (see 'Temporary saves and resuming').
#'
#' ### Multiple stochastic maps
#'
#' When multiple stochastic maps of the same trait are provided as a `"multiSimmap"`, the grafting is run with each of its maps.
#' The maps are alternative hypotheses of the evolution of the same trait (or range), used as alternative constraints.
#' **All the maps and the simulations are crossed**: each map is used for `nb_simulations` simulations, so `P` maps give `P * nb_simulations` grafted phylogenies.
#' This can lead to a quick inflation of computation time, thus a warning is sent if the total number of grafted phylogenies (`P * nb_simulations`) is more than **1000**.
#'
#' The output is a list with one element per stochastic map, named after the maps (the names of the `"multiSimmap"` if it has some, otherwise `"map_1"`, ..., `"map_P"`).
#' With `nb_simulations = 1`, each element is a grafted phylogeny. With several simulations, each element is a `"multiPhylo"` (see 'Multiple simulations')
#' with phylogenies named `"<map>_sim_1"`, `"<map>_sim_2"`, ... and the attributes `"seeds"` and `"failed"` of the map.
#' Each phylogeny can be reproduced alone with its map (as a single `simmap`) and its seed.
#'
#' **Seeds across maps**: by default (`same_seed_across_maps = FALSE`), each map has its own seeds, derived from `seed` (the first map uses `seed`, and it sets deterministically the seeds of the other maps),
#' so the random draws (positions and divergence times of the missing lineages) differ among maps. As a result, even with `nb_simulations = 1`, the differences among the grafted phylogenies reflect both
#' the differences among the maps and the stochasticity of the grafting.
#' With `same_seed_across_maps = TRUE`, the simulation `i` of every map uses the same seed, so the phylogenies of a same simulation differ only through the maps.
#' This introduces pseudo-replication, as the grafted phylogenies are not independent replicates of the stochastic process, and lineages grafted in nested clades that do not differ across the stochastic maps will be grafted identically across maps.
#' However, this option can be meaningful to disentangle the effect of grafting stochasticity from the uncertainty in attribute mapping (i.e., due to the variation across stochastic maps).
#' The seed of each phylogeny is recorded in its attribute `"seed"` in both cases, and all grafted phylogenies are reproducible.
#'
#' A map for which no simulation could be obtained is dropped from the output with a warning, and listed in the attribute `"failed_maps"` of the list
#' (data.frame with the columns `map` and `reason`). The function stops if no map gives any phylogeny.
#'
#' With `save_temp = TRUE`, each map and each simulation saves its own temporary file (see 'Temporary saves and resuming').
#'
#' ### Several traits
#'
#' The maps of several traits can be used at once to constrain grafting. `simmap` is then a list with one element per trait, each a `"simmap"` or a `"multiSimmap"`
#' (e.g., `simmap = list(color = color_simmap, elevation = elevation_simmap)`). The elements can be named after the traits (with different names that cannot contain `;`, `,`, `=` or `|`),
#' otherwise the traits are named `"trait_1"`, `"trait_2"`, ... All the maps must have the same tips, topology and branch lengths as the backbone `phy`.
#'
#' **A taxon can only be grafted on the parts of the branches that are in one of its allowed states, for every trait.**
#' The allowed states are provided for each trait, in the order of the list of maps (or named after the traits):
#' the global argument `allowed_states` is a list with one element per trait, e.g., `list(c("blue", "green"), NULL, "high")` for three traits,
#' and `missing_taxa_list$allowed_states` has such a list for each taxon.
#' A trait with `NULL` (or an empty vector, or `NA`) has no taxon-level value, so the global `allowed_states` of the trait is used for the taxon
#' (a taxon-level value replaces the global one, trait by trait, as with a single trait).
#' A trait with no states, neither at the taxon level nor globally, has all its states allowed (no restriction).
#' Other traits can still be restricted: `list(NULL, "high")` only restricts the second trait.
#'
#' With `return_simmap = TRUE`, `$simmap` is a list of updated simmaps, one per trait, named after the traits.
#' In each simmap, a grafted branch is entirely in the state of each trait at the point where it was grafted (each trait is inherited from the lineage it was grafted on).
#'
#' With a list of `"multiSimmap"` provided as `simmap`, the maps of the traits are paired: the grafting is run with the map 1 of every trait, then the map 2 of every trait, and so on.
#' **All the traits must therefore have the same number of maps** to be associated in a given grafting process.
#'
#' One of the traits can be treated as biogeographic ranges combined with any number of other traits.
#' Use a logical vector in `treat_states_as_ranges`to define which of the trait is to be treated as biogeographic ranges for inheritance.
#' The range logic is the one of 'Biogeographic ranges as states' for the range trait:
#' its allowed values for grafting are any ranges that encompass the allowed range.
#' For instance, a missing clade allowed in `"A;high"` can be grafted on stem branch pieces in `"A;high"`, `"AB;high"` or `"ABC;high"`,
#' whereas a missing clade allowed in `"AB;high"` only can be grafted on stem branch pieces in `"AB;high"` or `"ABC;high"`.
#'
#' The other traits are matched exactly, and are inherited as they are from the point where the clade is grafted: with `"AB"` and `"high"` at the graft point and the allowed range `"A"`,
#' the whole missing clade inherits `"A"` and `"high"`. **Only one trait can be treated as ranges** to prevent inflation of the number of combined allowed states to consider.
#'
#' ### Parallel computation
#'
#' The simulations based on the different stochastic maps and seeds are independent, so they can be run in parallel with the package `future` and `future.apply`.
#' **Both packages must be installed independently from phylograftR**.
#'
#' The grafting function does not manage the workers: **you must set a plan beforehand**, e.g., `future::plan(future::multisession, workers = 4)`,
#' and reset it afterwards with `future::plan(future::sequential)`. With the default `parallel = NULL`, the function uses the plan if there is one, `parallel = FALSE` ignores it.
#' All the `P * nb_simulations` simulations (with `P` stochastic maps per trait) are run as one set of tasks, so the workers are used evenly.
#'
#' The output is exactly the same as without parallelization.
#' With `verbose = TRUE`, the progress lines of the simulations are relayed **live** to the console (as messages, so they may be displayed in red in some consoles), with one extra line to inform when each simulation is done.
#' Warnings and other printed output of the simulations are relayed to the session when the tasks are collected (so they appear after the simulations, not live).
#'
#' Setting up the workers and sending the data to them has a time cost, so **parallelization only pays off with large backbone phylogenies, or many simulations or maps**.
#' As a rule of thumb, use parallel computation when the sequential run would last more than a minute or so, i.e., for large backbone phylogenies (500 tips or more) and several grafted phylogenies
#' (`nb_maps * nb_simulations`), or for 50 or more grafted phylogenies on small backbones.
#'
#' ### Temporary saves and resuming
#'
#' With `save_temp = TRUE`, each grafted phylogeny (one per simulation and per stochastic map) is saved in its own `.rds` file, built from `temp_file_path` by adding
#' the suffixes `"_map_<name>"` when a `"multiSimmap"` is used, then `"_sim_<k>"` when `nb_simulations > 1`.
#' For instance, with `temp_file_path = "dir/temp.rds"`:
#' * a single phylogeny uses `"dir/temp.rds"`;
#' * several simulations use `"dir/temp_sim_1.rds"`, `"dir/temp_sim_2.rds"`, ...;
#' * several maps use `"dir/temp_map_A.rds"`, `"dir/temp_map_B.rds"`, ...;
#' * several simulations across several maps use both suffixes as `"dir/temp_map_A_sim_1.rds"`;
#' * the prefix `"map_"` is not repeated if the name of the map already starts with it: maps named `"map_1"`, `"map_2"`, ... (default names of a `"multiSimmap"` without names) use `"dir/temp_map_1_sim_1.rds"`, `"dir/temp_map_2_sim_1.rds"`, ...
#'
#' With `force_simulations = TRUE`, `<k>` is the number of the attempt, not necessarily the ID to which the grafted phylogeny will be attributed to in the final output.
#' This is required to identify the appropriate seed used to produce each attempt; attempts that failed leave a file too for tractability.
#'
#' Temporary files can be read with `readRDS()` and used to plot the grafted phylogeny in its current state.
#' The object is a regular `"phylo"` with the attribute `"phylograftR_temp"` that stores what is needed to resume a run.
#' Once the phylogeny is fully grafted, the file is replaced by the complete output of the simulation (with `$simmap`, `$grafted_tips`, etc.).
#'
#' With `clean_temp_files = TRUE` (default), all the temporary files of the run are deleted once the function returns without crashing.
#' **A run that crashes or is interrupted never deletes its files**, so it can be resumed with `resume = TRUE`.
#' Use `clean_temp_files = FALSE` to keep the files after a successful run.
#'
#' With `resume = TRUE`, the function must be called again with **exactly the same arguments** as the interrupted run.
#' For each phylogeny, its temporary file is searched: a complete phylogeny is reused as it is, an unfinished one is continued from its last save, and a phylogeny without file is grafted from scratch.
#'
#' **Resuming is not equivalent to grafting the taxa left on the temporary phylogeny used as a new backbone**, with a `missing_taxa_list` restricted to these taxa:
#' the taxa already grafted would be treated as backbone species, so the sampling fractions of the birth-death models, the stem of the target clades,
#' the identification of the grafted tips and the updated `simmap` would be wrong, and a `simmap` of the initial backbone would not match the temporary phylogeny.
#' Use `resume = TRUE` instead.
#'
#' ### Successive graftings
#'
#' To graft the missing taxa and the missing clades on the same backbone, use [`graft_missing_taxa_and_clades()`][graft_missing_taxa_and_clades],
#' which chains both steps with a single set of inputs and a single seed, including with several simulations and/or stochastic maps.
#'
#' The output of this function can also be used as the `phy` of another grafting (e.g., to chain the steps by hand for a single grafted phylogeny).
#'
#' **The grafted tips and branches accumulate**: if `phy` has the `grafted_tips` element of a previous grafting, its flagged tips are kept as grafted
#' (they are still treated as backbone species by the grafting itself, e.g., to count the species used for the sampling fractions),
#' and the new taxa are added to them.
#' `grafted_tips` and `grafted_edges` of the output thus identify **all** the grafted taxa, not only those of the last step.
#' A warning is sent if `grafted_tips` does not match the tips of `phy` (e.g., after `ape::drop.tip()`):
#' use [`identify_grafted()`][identify_grafted] to recompute them first.
#'
#' If a `simmap` is used, provide the updated `simmap` of the previous step (`phy$simmap`, obtained with `return_simmap = TRUE`) to keep the same trait history.
#'
#'
#' @importFrom ape bind.tree branching.times extract.clade is.ultrametric
#'
#' @importFrom phytools bind.tip nodeHeights nodeheight
#'
#' @importFrom TreeSim corsim sim.bd.taxa.age
#'
#' @export
#'
#' @seealso Other functions from phylograftR:
#'  * [`phylograftR::build_missing_taxa_list()`][build_missing_taxa_list] to build a `missing_taxa_list` from a data.frame loaded in R, with clades defined by tips or node IDs.
#'  * [`phylograftR::build_missing_taxa_list_from_taxonomy()`][build_missing_taxa_list_from_taxonomy] to build a `missing_taxa_list` from taxonomic tables, with clades defined by taxonomic names.
#'  * [`phylograftR::build_total_richness_per_clades()`][build_total_richness_per_clades] and [`phylograftR::import_total_richness_per_clades()`][import_total_richness_per_clades] to prepare `total_richness_per_clades` for the unsampled species.
#'  * [`phylograftR::graft_missing_taxa()`][graft_missing_taxa] to graft taxa based on target clades and excluded subclades.
#'  * [`phylograftR::graft_missing_taxa_and_clades()`][graft_missing_taxa_and_clades] to graft missing taxa and missing clades in one run, with a single set of inputs.
#'  * [`phylograftR::check_grafting_plan()`][check_grafting_plan] to check a priori the feasibility of a grafting plan, before grafting.
#'  * [`phylograftR::check_grafting_constraints()`][check_grafting_constraints] to check a posteriori that grafted taxa respect their constraints.
#'  * [`phylograftR::extract_grafting_info()`][extract_grafting_info] to extract a posteriori information on the location of grafted lineages.
#'  * [`phylograftR::extract_sampling_info()`][extract_sampling_info] to extract a posteriori the richness and the sampling fraction of the clades in each grafted phylogeny.
#'  * [`phylograftR::extract_BD_model_summary()`][extract_BD_model_summary] to extract a posteriori information on the birth-death models fitted during grafting (with `return_BD_model_summary = TRUE`).
#'  * [`phylograftR::plot_grafted()`][plot_grafted] to plot grafted phylogenies.
#'
#' @author Maël Doré
#'
#' @examples
#' # --- Prepare data --- #
#'
#' # Create a toy backbone phylogeny: ultrametric, with a root age of 50 time units
#' set.seed(1234)
#' phy <- ape::rcoal(n = 30)
#' phy$edge.length <- phy$edge.length / max(ape::node.depth.edgelength(phy)) * 50
#'
#' # List the missing taxa to graft
#' missing_clades_list <- list(
#'   Taxon_name = c("M1", "M2", "M3", "M4"),
#'   # Sister_clade is named after Taxon_name (same names, same order)
#'   # M1 and M2 share the same sister clade: they are grafted together as one missing clade
#'   Sister_clade = list(M1 = c("t8", "t22"), M2 = c("t8", "t22"), M3 = c("t26", "t18"), M4 = "t5"))
#'
#' # --- Perform grafting --- #
#'
#' # Graft the missing clades
#' grafted_phy <- graft_missing_clades(phy = phy, missing_taxa_list = missing_clades_list,
#'                                     verbose = FALSE, seed = 1234)
#' plot(grafted_phy, cex = 0.7)
#'
#' # Highlight the grafted tips and branches in red
#' plot_grafted(grafted_phy, cex = 0.7)
#'
#'
#' # --- Produce several grafted phylogenies --- #
#'
#' # The grafting is stochastic: several simulations can be run at once from the same backbone and list
#' # (a "multiPhylo" named sim_1, sim_2, ...; sim_1 is the same as a single run with the same seed)
#' grafted_phys <- graft_missing_clades(phy = phy, missing_taxa_list = missing_clades_list,
#'                                       nb_simulations = 3, verbose = FALSE, seed = 1234)
#' names(grafted_phys)
#' # Seeds of the simulations, to reproduce each phylogeny alone
#' attr(grafted_phys, "seeds")
#'
#' # Plot phylos
#' old_par <- par()["mfrow"]
#' par(mfrow = c(1, 3))
#' plot_grafted(grafted_phys, index = 1, cex = 0.7, main = "Sim #1") # sim_1
#' plot_grafted(grafted_phys, index = 2, cex = 0.7, main = "Sim #2") # sim_2
#' plot_grafted(grafted_phys, index = 3, cex = 0.7, main = "Sim #3") # sim_3
#' par(old_par)
#'
#'
#' # --- Account for unsampled species --- #
#'
#' # Account for unsampled species with the total richness of the sister clades.
#' # All the unique sister clades must be listed (NA = unknown richness)
#' total_richness_per_clades <- list(
#'   Sister_clade = list(c("t8", "t22"), c("t26", "t18"), "t5"),
#'   total_richness = c(20, NA, 3))
#' grafted_phy_richness <- graft_missing_clades(phy = phy, missing_taxa_list = missing_clades_list,
#'                                              total_richness_per_clades = total_richness_per_clades,
#'                                              verbose = FALSE, seed = 1234)
#'
#' # Inspect the resulting clade richness and sampling fractions
#' extract_sampling_info(phy_grafted = grafted_phy_richness,
#'                       total_richness_per_clades = total_richness_per_clades)
#'
#'
#' # --- Apply attribute-based exclusions --- #
#'
#' # Restrict the grafting to some states of a stochastic character map (simmap) of the backbone
#' # The toy simmap has three states, "blue", "green" and "red"
#' data(toy_backbone)
#' data(toy_simmap)
#'
#' # List the missing taxa to graft
#' missing_clades_list <- list(
#'    Taxon_name = c("M1", "M2", "M3", "M4", "M5"),
#'    Sister_clade = list(M1 = c("t26", "t18"), M2 = c("t26", "t18"), M3 = c("t26", "t18"),
#'                        M4 = "t14", M5 = "t14"))
#'
#' # The simmap shows that the targeted stem branches recorded state shifts.
#' plot(toy_simmap, col = c("blue" = "dodgerblue", "green" = "limegreen", "red" = "firebrick"))
#'
#' # We can use 'allowed_states' to limit grafting on the "green" portions of the stem branches
#'    # The stem branch from the "bottom" clade shifts from "green" to "red"
#'    # The terminal (stem) branch of "t14" shift from "green" to "red" too
#' grafted_phy_states <- graft_missing_clades(phy = toy_backbone,
#'                                            missing_taxa_list = missing_clades_list,
#'                                            simmap = toy_simmap, allowed_states = "green",
#'                                            verbose = FALSE, seed = 1234)
#'
#' # Plot output phylogeny with colored grafts
#' plot_grafted(grafted_phy_states, use_simmap = FALSE, cex = 0.7)
#'
#' # The updated simmap is in the output: the new grafted clades branch from the "green" segments
#' # of the stem branches of their sister clades, and each newly grafted clades are entirely "green"
#' # Grafted branches are dashed lines, and grafted tips are labelled in red.
#' plot_grafted(grafted_phy_states,
#'              simmap_colors = c("blue" = "dodgerblue", "green" = "limegreen", "red" = "firebrick"))
#'
#'
#' # --- Use several stochastic maps (alternative hypotheses of trait evolution) as constraints --- #
#'
#' # A 'multiSimmap' gives several stochastic maps of the same trait:
#' # the grafting is run with each of them.
#' # Here, 3 maps are simulated from the states of the tips of the toy simmap.
#' tip_states <- phytools::getStates(toy_simmap, type = "tips")
#'
#' # (the random number generator of the session is restored afterwards)
#' had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
#' if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
#' set.seed(118)
#' toy_multiSimmap <- phytools::make.simmap(toy_backbone, tip_states,
#'                                          model = "ER", nsim = 3, message = FALSE)
#' if (had_seed)
#' { assign(".Random.seed", old_seed, envir = globalenv())
#' } else { rm(".Random.seed", envir = globalenv()) }
#'
#' # Graft using constraints from all 3 simmaps X 2 simulations per simmap
#' grafted_phys_maps <- graft_missing_clades(phy = toy_backbone,
#'                                          missing_taxa_list = missing_clades_list,
#'                                          simmap = toy_multiSimmap, allowed_states = "green",
#'                                          nb_simulations = 2, verbose = FALSE, seed = 1234)
#'
#' # Inspect output:
#' # A list with one element per simmap, each a multiPhylo with the simulations of the map
#' names(grafted_phys_maps)
#' names(grafted_phys_maps$map_2)
#' # The map and the seed of a phylogeny are included as attributes for reproducibility
#' attr(grafted_phys_maps$map_2[[1]], "map")
#' attr(grafted_phys_maps$map_2[[1]], "seed")
#'
#'
#' # --- Constraints from several traits at once --- #
#'
#' # Load the simmap for the second trait: 'toy_simmap_elevation' has two states: "high" and "low".
#' data(toy_simmap_elevation)
#'
#' # Provide the maps of the traits as a list
#' # The global 'allowed_states' has one element per trait (here, "green" color and "low" elevation).
#' grafted_phy_traits <- graft_missing_clades(phy = toy_backbone,
#'                                            missing_taxa_list = missing_clades_list,
#'                                            simmap = list(color = toy_simmap,
#'                                                          elevation = toy_simmap_elevation),
#'                                            allowed_states = list("green", "low"),
#'                                            verbose = FALSE, seed = 1234)
#'
#' # '$simmap' is a list of updated simmaps, one per trait
#' names(grafted_phy_traits$simmap)
#'
#' # Newly grafted clades can only be grafted on and harbor the allowed state in each trait
#' plot_grafted(grafted_phy_traits, trait = 1) # Only 'green'
#' plot_grafted(grafted_phy_traits, trait = 2) # Only 'low'
#'
#'
#' # --- Constraints from biogeographic ranges and another trait at once --- #
#'
#' # One of the traits can be treated as biogeographic ranges:
#' # the allowed ranges do not have to match exactly the range of target stem branch pieces,
#' # any allowed range comprised in a target range is valid (e.g., "A" can be grafted on "AB").
#' # Here, the first trait holds ranges.
#'
#' # Load the range simmap
#' data(toy_simmap_ranges)
#'
#' # The clades are grafted on stem branch pieces in ranges
#' # containing "A" or "B" and in elevation "low"
#' grafted_phy_ranges_traits <- graft_missing_clades(phy = toy_backbone,
#'     missing_taxa_list = missing_clades_list,
#'     simmap = list(biogeo = toy_simmap_ranges, elevation = toy_simmap_elevation),
#'     allowed_states = list(c("A", "B"), "low"),
#'     treat_states_as_ranges = c(biogeo = TRUE, elevation = FALSE),
#'     verbose = FALSE, seed = 1234)
#'
#' # '$simmap' is a list of updated simmaps, one per trait: ranges, and elevation
#' names(grafted_phy_ranges_traits$simmap)
#'
#' # Newly grafted clades can only harbor the allowed state/range in each trait
#' # They can be grafted on range that encompasses their allowed range (here, "AB")
#'
#' # Range: Grafted on "A", "B", or "AB", but inherit only "A" or "B".
#' plot_grafted(grafted_phy_traits, trait = 1)
#' # Elevation: Only 'low'
#' plot_grafted(grafted_phy_traits, trait = 2)
#'
#'


graft_missing_clades <- function (phy, # Backbone phylogeny
                                  missing_taxa_list, # List with Taxon_name = c(), and items named after Taxon_name: Sister_clade = list(X1 = c(), ...), allowed_states = list(X1 = c(), ...) (optional)
                                  min_tips = 5, # Minimum number of tips of the clade used to fit the birth-death model (the enclosing clade is used if the sister clade is smaller)
                                  return_BD_model_summary = FALSE, # Report the birth-death models fitted during grafting in the attribute "BD_model_summary" of the phylogenies?
                                  total_richness_per_clades = NULL, # NULL, or list with Sister_clade = list(c(), ...) and total_richness = c(...) (NA allowed). Total number of species of the clades accounting for the unsampled species that are neither present in the backbone, nor grafted.
                                  simmap = NULL, # NULL, or stochastic character map(s) (class "simmap" or "multiSimmap", or a list of them for several traits) of the backbone: restricts grafting to the parts of the stem branches in allowed states
                                  allowed_states = NULL, # States of the simmap where grafting is allowed. Default for all taxa, overridden by missing_taxa_list$allowed_states. NULL: all states
                                  treat_states_as_ranges = FALSE, # Are the states of the simmap biogeographic ranges to be treated as sets of areas? An allowed range matches the states that contain it. (only with a simmap)
                                  return_simmap = TRUE, # Add the updated simmap to the output ($simmap)? Only with a simmap
                                  min_valid_fraction = 0.1, # Warn for the clades with a smaller fraction of their stem branch in allowed states (only with a simmap)
                                  max_age_redraws = 1000, # Maximum number of redraws of the divergence time of a missing clade when it falls outside the allowed states (only with a simmap)
                                  seed = 1234,
                                  nb_simulations = 1, # Number of grafted phylogenies to produce in the same run (a multiPhylo if > 1)
                                  force_simulations = FALSE, # If TRUE, try new seeds until nb_simulations phylogenies are obtained (up to 10 x nb_simulations attempts)
                                  same_seed_across_maps = FALSE, # With a multiSimmap: FALSE = each map has its own seeds (derived from 'seed'); TRUE = all the maps use the same seeds
                                  parallel = NULL, # NULL: run in parallel if a 'future' plan with several workers is set; FALSE: sequential; TRUE: parallel (stops if not possible). Packages 'future' and 'future.apply' (suggested)
                                  save_temp = FALSE, # Save the grafted phylogenies during the process (partial every 'save_temp_every' missing clades, and complete once fully grafted)
                                  save_temp_every = NULL, # NULL: only save the complete phylogenies
                                  temp_file_path = NULL, # Default = "temp_phy_from_grafting.rds" in the working directory
                                  clean_temp_files = TRUE, # Delete all the temporary files once the run is completed without crashing?
                                  resume = FALSE, # Resume an interrupted run from its temporary files (same arguments)
                                  ultrametric_tol = .Machine$double.eps^0.5, # Tolerance used by ape::is.ultrametric() for the ultrametricity checks
                                  verbose = TRUE)
{
  ### ---- Check input validity ---- ###
  {
    ## Check 'nb_simulations' and 'force_simulations'
    check_nb_simulations(nb_simulations = nb_simulations, force_simulations = force_simulations)
    check_parallel(parallel)
    check_same_seed_across_maps(same_seed_across_maps)
    check_save_temp(save_temp = save_temp, save_temp_every = save_temp_every, resume = resume, clean_temp_files = clean_temp_files)

    ## The backbone must be ultrametric (error otherwise). It is never modified: making it ultrametric is left to the user
    check_backbone_ultrametric(phy = phy, tol = ultrametric_tol)

    ## The backbone must be binary (error otherwise): polytomies are not handled, and resolving them is left to the user
    check_backbone_binary(phy = phy)

    ## Check 'return_BD_model_summary'
    if (!is.logical(return_BD_model_summary) || length(return_BD_model_summary) != 1 || is.na(return_BD_model_summary))
    {
      stop("'return_BD_model_summary' must be TRUE or FALSE")
    }

    ## Check 'min_tips'
    if (!is.numeric(min_tips) || length(min_tips) != 1 || min_tips < 3)
    {
      stop("'min_tips' must be a single number >= 3")
    }
    if (length(phy$tip.label) < min_tips)
    {
      stop("Backbone phylogeny too small to fit a birth-death model (< ", min_tips, " tips).\n",
           "Lower 'min_tips' or provide a larger backbone phylogeny.")
    }

    ## Check the structure of missing_taxa_list: Taxon_name, and Sister_clade (same length and names identical to Taxon_name, in the same order)
    validate_missing_taxa_list(missing_taxa_list, clade_item = "Sister_clade", optional_items = "allowed_states")
    n_missing <- length(missing_taxa_list$Taxon_name)

    ## Species attributes: 'simmap', 'allowed_states', 'min_valid_fraction' and 'max_age_redraws'
    # The states of each taxon are resolved below, once the simmap is validated and the backbone labelled
    use_states <- !is.null(simmap)
    simmap_input <- check_simmap_input(simmap) # The maps (a single one, or the maps of a 'multiSimmap'), their names and whether the output is a list of maps
    if (!is.numeric(min_valid_fraction) || length(min_valid_fraction) != 1 || is.na(min_valid_fraction) || min_valid_fraction < 0 || min_valid_fraction > 1)
    {
      stop("'min_valid_fraction' must be a single number between 0 and 1")
    }
    if (!is.logical(return_simmap) || length(return_simmap) != 1 || is.na(return_simmap))
    {
      stop("'return_simmap' must be TRUE or FALSE")
    }
    # 'treat_states_as_ranges': TRUE or FALSE for a single map (or no map), with the maps of several traits a logical vector with one value per trait (one TRUE at most: the range trait)
    range_trait <- NULL # Position of the trait treated as ranges (several traits)
    if (is.null(simmap_input$traits))
    {
      if (!is.logical(treat_states_as_ranges) || length(treat_states_as_ranges) != 1 || is.na(treat_states_as_ranges))
      {
        stop("'treat_states_as_ranges' must be TRUE or FALSE (a logical vector with one value per trait is used with the maps of several traits)")
      }
    } else {
      range_trait <- resolve_range_trait(treat_states_as_ranges, trait_names = simmap_input$traits, traits_named = simmap_input$traits_named)
      treat_states_as_ranges <- FALSE # With several traits, the range trait is handled through 'range_trait'
    }
    if (!is.numeric(max_age_redraws) || length(max_age_redraws) != 1 || is.na(max_age_redraws) || max_age_redraws < 1 || max_age_redraws != round(max_age_redraws))
    {
      stop("'max_age_redraws' must be a single positive integer")
    }
    if (use_states)
    {
      warn_if_simmap_unused(allowed_states_taxa = missing_taxa_list$allowed_states, allowed_states = allowed_states, return_simmap = return_simmap)
    } else {
      if (treat_states_as_ranges)
      {
        stop("'treat_states_as_ranges = TRUE' requires a 'simmap', whose states are the biogeographic ranges of the branches of the backbone.")
      }
      states_in_list <- any(vapply(missing_taxa_list$allowed_states, function (x) length(x) > 0 && !all(is.na(x)), logical(1)))
      if (!is.null(allowed_states) || states_in_list)
      {
        stop("'allowed_states' (or 'missing_taxa_list$allowed_states') requires a 'simmap', which gives the states of the branches of the backbone.")
      }
    }

    ## Check that taxa names are truly missing from the backbone
    if (any(missing_taxa_list$Taxon_name %in% phy$tip.label))
      stop("Taxon_name must be absent from the backbone phylogeny. Present: ",
           paste(intersect(missing_taxa_list$Taxon_name, phy$tip.label), collapse = ", "))

    ## Check that all tips used to define sister clades are present in the backbone
    all_sister_clade_tips <- unique(unlist(missing_taxa_list$Sister_clade))
    if (!all(all_sister_clade_tips %in% phy$tip.label))
    {
      stop("Some tip labels provided to locate MRCA nodes of sister clades are missing from the backbone phylogeny\n",
           "Missing tips: ", paste(setdiff(all_sister_clade_tips, phy$tip.label), collapse = ", "))
    }

    ## temp_file_path
    # If provided, must be a single path ending with ".rds", in an existing and writable directory
    check_temp_file_path(temp_file_path = temp_file_path)
    # Absolute path (in the main session), so the workers of a parallel run write in the same place
    if (save_temp) { temp_file_path <- resolve_temp_file_path(temp_file_path) }

    ## Richness of the clades (unsampled species)
    # Validates 'total_richness_per_clades' if provided, and derives the number of unsampled species of each node of the backbone.
    # Always computed: it also provides the taxa still to graft to include in the sampling fraction of the BD models
    richness_info <- build_richness_info(phy = phy, missing_taxa_names = missing_taxa_list$Taxon_name,
                                         missing_clades = missing_taxa_list$Sister_clade,
                                         mode = "sister", total_richness_per_clades = total_richness_per_clades,
                                         missing_clade_names = missing_taxa_list[["Sister_clade_name"]])
  }

  ## Label the internal nodes of the backbone, to identify them in the grafted tree (node IDs change after each graft) and restore the original node labels at the end
  labelled_backbone <- label_backbone_nodes(phy)
  phy <- labelled_backbone$phy

  # Root age: constant during grafting (all clades' tips reach the present) => computed once
  root_age <- max(phytools::nodeHeights(tree = phy)[, 2])

  if (verbose) cat_progress(paste0(Sys.time(), " - Start identification and ordering of sister-clades\n"))

  # Identify sister-clades and order by clade size
  # Since nested clades are always smaller than their higher parents, this is equivalent to order by nesting scheme
  groups <- group_and_order_clades(phy, missing_taxa_list$Sister_clade)
  n_groups <- length(groups$group_clade_tips)

  # Stop before grafting if a sister clade is the whole tree: it has no stem to graft on
  root_node <- setdiff(phy$edge[, 1], phy$edge[, 2])
  is_whole_tree <- vapply(groups$group_clade_tips, function (tips) get_clade_node(phy, tips) == root_node, logical(1))
  if (any(is_whole_tree))
  {
    stop("Sister clade defined by ", paste(groups$group_clade_tips[[which(is_whole_tree)[1]]], collapse = ", "),
         " is the whole tree: it has no stem to graft on")
  }

  ### ---- Prepare the maps ---- ###

  # Everything that depends on the map (the tracker of the states, the resolution of the allowed states, and the checks of the branches available) is prepared before any simulation,
  # for each map: any problem stops the run at once, and the message states the map when several maps are used
  prepare_map <- function (simmap_k)
  {
    ## With a simmap: validate it, start following the states of the branches through grafting, and resolve the allowed states of each taxon
    # The resolved list (one character vector per taxon, no NULL) replaces the item in the list, so it follows the taxa when they are reordered
    tracker <- NULL
    if (use_states)
    {
      if (inherits(simmap_k, "phylograftR_trait_maps"))
      {
        # Maps of several traits: merged in a composite simmap (one state per combination of states), the allowed states of each taxon are resolved among the composite states
        merged <- merge_trait_simmaps(phy = phy, trait_maps = simmap_k)
        tracker <- start_state_tracking(phy = phy, simmap = merged$simmap)
        tracker$traits <- merged$traits # To split the updated simmap in one simmap per trait at the end
        if (is.null(range_trait))
        {
          missing_taxa_list$allowed_states <- resolve_trait_allowed_states(allowed_states_taxa = missing_taxa_list$allowed_states, allowed_states = allowed_states,
                                                                           traits = merged$traits, composite_states = tracker$states, taxon_names = missing_taxa_list$Taxon_name)
        } else {
          # One trait is treated as biogeographic ranges: acceptable composite states, candidate ranges to inherit (the other traits are inherited as they are) and inherited composite states
          resolved <- resolve_trait_allowed_ranges(allowed_states_taxa = missing_taxa_list$allowed_states, allowed_states = allowed_states, traits = merged$traits,
                                                   composite_states = tracker$states, taxon_names = missing_taxa_list$Taxon_name, range_trait = range_trait)
          missing_taxa_list$allowed_states <- resolved$allowed_states
          missing_taxa_list$range_candidates <- resolved$range_candidates
          tracker <- extend_tracker_states(tracker = tracker, extra_states = resolved$inherited_states)
        }
      } else if (treat_states_as_ranges) {
        tracker <- start_state_tracking(phy = phy, simmap = simmap_k)
        # Allowed ranges are resolved into the acceptable states (the states containing an allowed range), used to restrict grafting, and the candidate ranges of each state
        resolved <- resolve_allowed_ranges(allowed_states_taxa = missing_taxa_list$allowed_states, allowed_states = allowed_states,
                                           states = tracker$states, taxon_names = missing_taxa_list$Taxon_name)
        missing_taxa_list$allowed_states <- resolved$allowed_states # Allowed states adjusted to the ones observed in the simmap
        missing_taxa_list$range_candidates <- resolved$range_candidates # List of ranges that can be inherited by the taxa, based on which allowed state it is grafted on
        tracker <- extend_tracker_states(tracker = tracker, extra_states = resolved$inherited_states) # Ranges inherited that are not states of the simmap (need to be added to update the next allowed states)
      } else {
        tracker <- start_state_tracking(phy = phy, simmap = simmap_k)
        missing_taxa_list$allowed_states <- resolve_allowed_states(allowed_states_taxa = missing_taxa_list$allowed_states, allowed_states = allowed_states,
                                                                   states = tracker$states, taxon_names = missing_taxa_list$Taxon_name)
      }
    }

    ## With a simmap: check before grafting that the stem branch of each sister clade can receive its missing clade
    if (use_states)
    {
      # Taxa grafted together as one missing clade must share their allowed states
      # (with ranges, they must also share the ranges they inherit in each state: the whole missing clade inherits one range)
      describe_states <- function (i)
      {
        description <- paste(sort(unique(missing_taxa_list$allowed_states[[i]])), collapse = ", ")
        if (!is.null(missing_taxa_list$range_candidates))
        {
          candidates <- missing_taxa_list$range_candidates[[i]]
          candidates <- candidates[order(names(candidates), method = "radix")]
          description <- paste0(description, "; ranges inherited: ", paste0(names(candidates), " -> ", vapply(candidates, function (x) paste(sort(x, method = "radix"), collapse = "|"), character(1)), collapse = ", "))
        }
        description
      }
      states_of_group <- lapply(seq_len(n_groups), function (g)
      {
        in_group <- which(groups$group_ID == g)
        vapply(stats::setNames(in_group, missing_taxa_list$Taxon_name[in_group]), describe_states, character(1))
      })
      inconsistent <- which(vapply(states_of_group, function (x) length(unique(x)) > 1, logical(1)))
      if (length(inconsistent) > 0)
      {
        n_show <- min(length(inconsistent), 10)
        stop(length(inconsistent), " missing clade(s) have taxa with different allowed states: taxa with the same sister clade are grafted together as one missing clade, so they must share their allowed states.\n",
             paste0("  - sister clade tips: ", vapply(groups$group_clade_tips[inconsistent[seq_len(n_show)]], paste, character(1), collapse = ", "), "; ",
                    vapply(inconsistent[seq_len(n_show)], function (g) { x <- states_of_group[[g]][order(names(states_of_group[[g]]))]; paste0(names(x), " (", x, ")", collapse = ", ") }, character(1)), collapse = "\n"),
             if (length(inconsistent) > n_show) paste0("\n  ... and ", length(inconsistent) - n_show, " more") else "",
             "\nAdjust 'allowed_states' (global or in missing_taxa_list), or give these taxa different sister clades.")
      }

      # The stem branch of the sister clade must have a piece in the allowed states, and the share of its length in these states is its share of the time window of the divergence time
      group_allowed_states <- lapply(seq_len(n_groups), function (g) missing_taxa_list$allowed_states[[which(groups$group_ID == g)[1]]])
      backbone_edge_ages <- root_age - phytools::nodeHeights(phy)
      stem_fraction <- vapply(seq_len(n_groups), function (g)
      {
        stem_node <- get_clade_node(phy, groups$group_clade_tips[[g]])
        stem_length <- phy$edge.length[match(stem_node, phy$edge[, 2])]
        stem_segments <- get_allowed_segments_tracked(tracker = tracker, phy = phy, nodes = stem_node, allowed_states = group_allowed_states[[g]], edge_ages = backbone_edge_ages)
        sum(stem_segments$to - stem_segments$from) / stem_length
      }, numeric(1))
      no_state_groups <- which(stem_fraction == 0)
      if (length(no_state_groups) > 0)
      {
        n_show <- min(length(no_state_groups), 10)
        stop(length(no_state_groups), " missing clade(s) have no piece of the stem branch of their sister clade in their allowed states.\n",
             paste0("  - sister clade tips: ", vapply(groups$group_clade_tips[no_state_groups[seq_len(n_show)]], paste, character(1), collapse = ", "),
                    "; allowed states: ", vapply(group_allowed_states[no_state_groups[seq_len(n_show)]], paste, character(1), collapse = ", "), collapse = "\n"),
             if (length(no_state_groups) > n_show) paste0("\n  ... and ", length(no_state_groups) - n_show, " more") else "",
             "\nAdjust 'allowed_states' (global or in missing_taxa_list) for these taxa.")
      }
      low_fraction <- which(stem_fraction < min_valid_fraction)
      if (length(low_fraction) > 0)
      {
        n_show <- min(length(low_fraction), 10)
        low_groups <- low_fraction[order(stem_fraction[low_fraction])][seq_len(n_show)]
        warning(length(low_fraction), " missing clade(s) have less than ", format(100 * min_valid_fraction), "% of the stem branch of their sister clade in their allowed states ",
                "('min_valid_fraction' = ", min_valid_fraction, "): their divergence times are concentrated on a small part of the stem branch.\n",
                paste0("  - sister clade tips: ", vapply(groups$group_clade_tips[low_groups], paste, character(1), collapse = ", "),
                       "; ", sprintf("%.2f%%", 100 * stem_fraction[low_groups]), " in allowed states", collapse = "\n"),
                if (length(low_fraction) > n_show) paste0("\n  ... and ", length(low_fraction) - n_show, " more") else "",
                call. = FALSE)
      }
    }

    list(tracker = tracker, missing_taxa_list = missing_taxa_list)
  }
  prepared_maps <- lapply(seq_along(simmap_input$maps), function (k)
  {
    with_map_context(prepare_map(simmap_input$maps[[k]]), map_name = simmap_input$names[k])
  })

  ### ---- Temporary saves ---- ###

  # Tags of the maps in the names of the temporary files (maps never share a file)
  map_tags <- temp_map_tags(simmap_input$names)

  # Warn once, before any simulation, if 'save_temp_every' is larger than the number of missing clades to graft: nothing would be saved before the phylogeny is complete
  if (save_temp && !is.null(save_temp_every))
  {
    n_save_units <- vapply(prepared_maps, function (prepared)
    {
      length(group_and_order_clades(phy, prepared$missing_taxa_list$Sister_clade)$group_clade_tips)
    }, numeric(1))
    warn_save_temp_every(save_temp_every = save_temp_every, n_units = n_save_units, unit = "missing clades", map_names = simmap_input$names)
  }

  ### ---- Simulations ---- ###

  # Taxa already grafted on the input phylogeny, if it is the output of a previous grafting (see 'Successive graftings')
  previously_grafted <- get_previously_grafted(phy)

  # Function to produce one simulation = one grafted phylogeny, from the backbone, the tracker for states and the list of taxa of a map (prepared above), and the associated seed and index
  simulate_one <- function (tracker, missing_taxa_list, map_name, sim_seed, sim_index, verbose_sim)
  {
    phy <- phy
    verbose <- verbose_sim
    # With several simulations, the progress messages state the simulation they belong to
    # (and the map, if the maps of a 'multiSimmap' are used)
    sim_label <- paste0(if (!is.null(map_name)) paste0(" - Map ", map_name), if (nb_simulations > 1) paste0(" - Simulation n\u00b0", sim_index), collapse = "")
    temp_file_path <- temp_file_path_simulation(temp_file_path = temp_file_path, index = sim_index, multiple = nb_simulations > 1, map_name = map_name,
                                                map_tag = if (is.null(map_name)) NULL else map_tags[[map_name]])

    ## Temporary saves: signature of the inputs of this simulation (stored in its files), and resume from its file if requested
    signature <- NULL
    resumed <- NULL
    if (save_temp)
    {
      signature <- temp_signature(phy = phy, missing_taxa_list = missing_taxa_list, tracker = tracker,
                                  options = list(treat_states_as_ranges = treat_states_as_ranges, min_tips = min_tips, return_BD_model_summary = return_BD_model_summary, max_age_redraws = max_age_redraws,
                                                 ultrametric_tol = ultrametric_tol, richness = richness_info$table,
                                                 sim_seed = sim_seed, sim_index = sim_index, map_name = map_name))
      if (resume)
      {
        resumed <- read_resume_state(path = temp_file_path, signature = signature)
        # A complete phylogeny is reused as it is
        if (!is.null(resumed) && identical(resumed$status, "complete"))
        {
          if (verbose) cat_progress(paste0(Sys.time(), sim_label, " - Complete phylogeny found in the temporary file: reused\n"))
          return(resumed$phy)
        }
        if (verbose && is.null(resumed)) cat_progress(paste0(Sys.time(), sim_label, " - No temporary file found: grafting from scratch\n"))
      }
    }

    ## Set seed of the simulation, for the duration of the simulation only (the global RNG state is restored on exit)
    set_local_seed(sim_seed)

    ## Randomize the order of taxa so it has no influence on the pattern of grafting
    random_order <- sample.int(n_missing)
    missing_taxa_list <- lapply(X = missing_taxa_list, FUN = function (x) { x[random_order] })

    # Groups of taxa with the same sister clade, in the random order of the taxa
    # Since nested clades are always smaller than their higher parents, ordering by clade size is equivalent to order by nesting scheme
    groups <- group_and_order_clades(phy, missing_taxa_list$Sister_clade)
    n_groups <- length(groups$group_clade_tips)

    if (verbose) cat_progress(paste0(Sys.time(), sim_label, " - Start grafting process per missing clades\n"))

    # Initiate number of taxa and missing clades grafted
    nb_taxa_grafted <- 0
    nb_missing_clades_grafted <- 0
    # Records of the birth-death models fitted (one per missing clade), for the summary
    BD_records <- list()

    # Resume: restart from the phylogeny, the states and the random number generator saved with the last progress (the missing clades already grafted are skipped)
    if (!is.null(resumed))
    {
      phy <- resumed$phy
      tracker <- resumed$state$tracker
      nb_taxa_grafted <- resumed$state$counters$nb_taxa_grafted
      nb_missing_clades_grafted <- resumed$state$counters$nb_missing_clades_grafted
      if (!is.null(resumed$state$bd_cache)) { BD_records <- resumed$state$bd_cache } # The records of the models fitted before the interruption
      set_rng_state(resumed$state$rng)
      if (verbose) cat_progress(paste0(Sys.time(), sim_label, " - Resuming from the temporary file: ", nb_missing_clades_grafted, "/", n_groups, " missing clades already grafted\n"))
    }

    # Loop per ordered clades
    for (i in groups$group_order[seq_along(groups$group_order) > nb_missing_clades_grafted])
    {
      # Extract ID of taxa in group n°i
      taxa_ID_i <- which(groups$group_ID == i)
      # Extract associated data
      missing_taxa_list_i <- lapply(X = missing_taxa_list, FUN = function (x) { x[taxa_ID_i] })
      # Extract the tips defining the sister clade
      sister_clade_tips_i <- groups$group_clade_tips[[i]]
      # Get number of taxa to include in this missing clade
      nb_missing_taxa <- length(taxa_ID_i)

      # Identify MRCA node and stem node in grafted tree
      # Node is recomputed from tips because MRCA node IDs change after each graft
      MRCA_node_i <- get_clade_node(phy, sister_clade_tips_i)
      stem_node_i <- get_parent_node(phy, MRCA_node_i)
      is_single_tip <- length(sister_clade_tips_i) == 1

      # Stop for special case where the sister clade is the whole tree
      if (is.na(stem_node_i))
      {
        stop("Sister clade defined by ", paste(sister_clade_tips_i, collapse = ", "), " is the whole tree: it has no stem to graft on")
      }

      # Extract stem age
      stem_age_i <- root_age - phytools::nodeheight(tree = phy, node = stem_node_i)
      upper_age_i <- stem_age_i

      ## Deal with different cases
      if (is_single_tip)
      {
        ## Case for single tips

        # Only its stem branch is available,
        # so only the stem age is provided to TreeSim::corsim()
        divergence_times_i <- stem_age_i
        # Lower bound is set to zero as the target branch is a tip
        lower_age_i <- 0

      } else {

        ## Case for true sister-clades

        sister_clade_tree_i <- ape::extract.clade(phy = phy, node = MRCA_node_i)

        # Get branching times within the sister clade
        divergence_times_i <- ape::branching.times(sister_clade_tree_i)
        # Use the crown age of the sister clade as the lower bound to simulate the divergence age
        # to force the divergence age to be on the stem branch of the sister-clade
        lower_age_i <- max(divergence_times_i)
      }

      ## Fit Birth-Death on the sister-clade, or on the smallest enclosing clade with >= min_tips tips
      # Stop at the root if reached
      # Sampling fraction of the crown group of the fitted clade: accounts for the taxa still to graft and the unsampled species nested in it
      BD_i <- fit_bd_on_clade(phy = phy, node = MRCA_node_i, min_tips = min_tips, richness_info = richness_info)
      # Record the model for the summary
      if (return_BD_model_summary)
      {
        BD_records[[length(BD_records) + 1]] <- build_bd_record(fit = BD_i, phy = phy, initial_tips = sister_clade_tips_i, taxa = missing_taxa_list_i$Taxon_name,
                                                                richness_info = richness_info, min_tips = min_tips,
                                                                clade_name = get_clade_name_of_taxa(missing_taxa_list_i$Sister_clade_name))
      }

      # Compute crown age of the sister-clade Age of the sister clade's MRCA node and
      MRCA_age_i <- root_age - phytools::nodeheight(tree = phy, node = MRCA_node_i)
      # Extract stem branch length
      stem_branch_length_i <- phy$edge.length[match(MRCA_node_i, phy$edge[, 2])]

      # With a simmap: pieces of the stem branch in the allowed states of the missing clade
      allowed_states_i <- NULL
      range_candidates_i <- NULL
      if (use_states)
      {
        allowed_states_i <- missing_taxa_list_i$allowed_states[[1]] # Same states for all the taxa of the missing clade (checked before grafting)
        range_candidates_i <- missing_taxa_list_i$range_candidates[[1]] # Same ranges to inherit for all the taxa of the missing clade (checked before grafting). NULL without ranges
        edge_ages_i <- root_age - phytools::nodeHeights(phy)
        stem_segments_i <- get_allowed_segments_tracked(tracker = tracker, phy = phy, nodes = MRCA_node_i, allowed_states = allowed_states_i, edge_ages = edge_ages_i)
      }

      ## Simulate the missing divergence time with TreeSim::corsim
      # With a simmap, the time is drawn again if it falls in a part of the stem branch that is not in an allowed state:
      # a truncated draw by rejection, which is the exact distribution of the divergence time conditioned on the allowed states
      n_redraws <- 0
      repeat
      {
        new_divergence_times_i <- TreeSim::corsim(
            x = divergence_times_i, lambda = BD_i$b, mu = BD_i$d,
            missing = 1, # The branch leading to the missing clade
            told = upper_age_i, # The stem age
            tyoung = lower_age_i) # The crown age (or 0 for tips)
        # Extract the divergence times for the missing clade
        divergence_time_missing_clade_i <- extract_new_divergence_times(all_times = new_divergence_times_i, old_times = divergence_times_i)

        if (!use_states) { break }
        usable <- nrow(get_segments_crossing_age(phy = phy, segments = stem_segments_i, age = divergence_time_missing_clade_i, root_age = root_age, edge_ages = edge_ages_i)) > 0
        if (usable) { break }

        n_redraws <- n_redraws + 1
        if (n_redraws > max_age_redraws)
        {
          stop_simulation_failure("No usable divergence time was found for the missing clade (taxa: ", paste(utils::head(missing_taxa_list_i$Taxon_name, 10), collapse = ", "),
               if (nb_missing_taxa > 10) ", ..." else "", ") on the stem branch of its sister clade (tips: ", paste(sister_clade_tips_i, collapse = ", "),
               ") after ", max_age_redraws, " redraws ('max_age_redraws').\n",
               "Its allowed states: ", paste(allowed_states_i, collapse = ", "), ".\n",
               "Time window of the divergence time (stem branch of the sister clade): from age ", signif(lower_age_i, 4), " to age ", signif(upper_age_i, 4), ". ",
               "Share of this window in the allowed states: ", sprintf("%.2f%%", 100 * sum(stem_segments_i$to - stem_segments_i$from) / stem_branch_length_i), ".\n",
               "The parts of the stem branch in these states are too small compared to the time window of the divergence time.\n",
               "Increase 'max_age_redraws', or extend the allowed states.")
        }
      }

      # Compute position of the graft on the stem branch
      position_i <- min(max(0, divergence_time_missing_clade_i - MRCA_age_i), stem_branch_length_i)

      ## Graft missing clades
      if (nb_missing_taxa == 1)
      {
        ## Case where the missing 'clade' is a single tip

        # Graft the unique tip
        phy_before_graft <- phy
        phy <- phytools::bind.tip(tree = phy, tip.label = missing_taxa_list_i$Taxon_name,
                                  edge.length = divergence_time_missing_clade_i,
                                  where = MRCA_node_i, position = position_i)
        # With a simmap: the new taxon takes the state of the point where it was grafted, and the new node is labelled to keep following the branches
        if (use_states)
        {
          tracked <- track_graft(tracker = tracker, phy_before = phy_before_graft, phy_after = phy, node = MRCA_node_i, position = position_i,
                                 tip_label = missing_taxa_list_i$Taxon_name, allowed_states = allowed_states_i, range_candidates = range_candidates_i, edge_ages = edge_ages_i)
          phy <- tracked$phy
          tracker <- tracked$tracker
        }
      } else {

        ## Case where the missing 'clade' is a true clade (nb_missing_taxa > 1)

        ## Grow a tree with the requested number of missing taxa under the same process as the sister-clade,
        # conditioned on BOTH the number of taxa and the stem age (= the divergence time drawn with TreeSim::corsim)
        missing_clade_i <- TreeSim::sim.bd.taxa.age(n = nb_missing_taxa, numbsim = 1,
                                                    lambda = BD_i$b, mu = BD_i$d,
                                                    frac = 1, age = divergence_time_missing_clade_i,
                                                    mrca = FALSE)[[1]] # mrca = FALSE: 'age' is the stem age (time since origin)
        missing_clade_i$tip.label <- missing_taxa_list_i$Taxon_name

        # Graft the generated subclade
        phy_before_graft <- phy
        phy <- ape::bind.tree(x = phy, y = missing_clade_i, where = MRCA_node_i, position = position_i)
        # With a simmap: the whole missing clade takes the state of the point where it was grafted, and the new nodes are labelled to keep following the branches
        if (use_states)
        {
          tracked <- track_graft_subtree(tracker = tracker, phy_before = phy_before_graft, phy_after = phy, node = MRCA_node_i, position = position_i,
                                         tip_labels = missing_taxa_list_i$Taxon_name, allowed_states = allowed_states_i, range_candidates = range_candidates_i, edge_ages = edge_ages_i)
          phy <- tracked$phy
          tracker <- tracked$tracker
        }
      }

      # Enforce ultrametricity for the new terminal branches only (backbone branches are left untouched)
      phy <- enforce_ultrametry_new_tips(phy = phy, tip_labels = missing_taxa_list_i$Taxon_name, root_age = root_age)

      # Update counts of grafted taxa and grafted missing clades
      nb_taxa_grafted <- nb_taxa_grafted + nb_missing_taxa
      nb_missing_clades_grafted <- nb_missing_clades_grafted + 1

      # Save the progress if requested (the phylogeny is saved with its original node labels restored)
      if (save_temp && !is.null(save_temp_every) && (nb_missing_clades_grafted %% save_temp_every == 0))
      {
        save_temp_progress(path = temp_file_path, phy = phy, labelled_backbone = labelled_backbone, signature = signature, sim_seed = sim_seed,
                           done = nb_missing_clades_grafted, total = n_groups, unit = "missing clades", tracker = tracker, bd_cache = BD_records,
                           counters = list(nb_taxa_grafted = nb_taxa_grafted, nb_missing_clades_grafted = nb_missing_clades_grafted))
      }

      if (verbose && (nb_missing_clades_grafted %% 10 == 0))
      {
        cat_progress(paste0(Sys.time(), sim_label, " - Missing taxa grafted within clades n\u00b0", nb_missing_clades_grafted, "/", n_groups,
                   " - Taxa n\u00b0", nb_taxa_grafted, "/", n_missing, "\n"))
      }
    }

    # Final check of ultrametricity (can take a long time for large phylogenies)
    is_ultrametric <- ape::is.ultrametric(phy, tol = ultrametric_tol)
    if (!is_ultrametric)
    {
      if (verbose) { cat_progress(paste0(Sys.time(), sim_label, " - Ensure the ultrametricity of the final tree\n") )}
      # Force ultrametry to avoid issue with bad rounding
      phy <- enforce_ultrametry_new_tips(phy = phy, tip_labels = missing_taxa_list$Taxon_name, root_age = root_age)
    }

    # Restore the original node labels (none if the backbone had none, and an empty string for the nodes created by grafting otherwise)
    phy_tracked <- phy # Save the tracked phylogeny to use to build the updated simmap below
    phy <- restore_node_labels(phy = phy_tracked, labelled = labelled_backbone)

    # With a simmap: the updated simmap of the grafted tree, built from the states followed during grafting (before the grafted elements are added)
    updated_simmap <- NULL
    if (use_states && return_simmap) { updated_simmap <- build_updated_simmap(tracker = tracker, phy_tracked = phy_tracked, phy = phy) }
    # With several traits: the updated composite simmap is split in one simmap per trait (named after the traits)
    if (!is.null(updated_simmap) && !is.null(tracker$traits)) { updated_simmap <- split_trait_simmap(simmap = updated_simmap, traits = tracker$traits) }

    # Add the elements identifying the grafted tips and branches
    # Previously grafted tips are kept if 'phy' was already grafted (the flags accumulate over successive graftings)
    phy <- identify_grafted(phy = phy, grafted_taxa = c(previously_grafted, missing_taxa_list$Taxon_name))
    if (!is.null(updated_simmap)) phy$simmap <- updated_simmap
    # Summary of the birth-death models fitted (one per missing clade)
    if (return_BD_model_summary) { attr(phy, "BD_model_summary") <- assemble_bd_summary(BD_records, type = "clades") }

    # Save the complete phylogeny, which replaces the saved progress
    if (save_temp) { save_temp_complete(path = temp_file_path, phy = phy, signature = signature) }

    return(phy)
  }

  ## Run the simulations for the given nb of iterations, and forcing rule
  # With a 'multiSimmap': a list with the simulations of each map
  phy_all_sims <- run_maps(simulate_one = simulate_one, prepared = prepared_maps, map_names = simmap_input$names, multiple = simmap_input$multiple,
                           nb_simulations = nb_simulations, force_simulations = force_simulations, seed = seed, same_seed_across_maps = same_seed_across_maps, verbose = verbose, parallel = parallel)

  # Delete all the temporary files of the run: only reached if the run was completed without crashing (a crash keeps the files, so the run can be resumed)
  if (save_temp && clean_temp_files)
  {
    removed_files <- remove_temp_files(temp_file_path = temp_file_path, map_names = simmap_input$names, map_tags = map_tags,
                                       nb_simulations = nb_simulations, force_simulations = force_simulations)
    if (verbose && length(removed_files) > 0) { cat_progress(paste0(Sys.time(), " - ", length(removed_files), " temporary file(s) deleted\n")) }
  }

  # Return output
  return(phy_all_sims)
}
