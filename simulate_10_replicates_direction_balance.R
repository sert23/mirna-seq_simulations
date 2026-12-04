#!/usr/bin/env Rscript
# Matched-mouse liver and spleen simulations across ten DE-direction balances.
# This creates simulations only. DE, ROC and AUC analysis are deliberately
# deferred until the matrices have been reviewed.

project_root <- "/Users/ernesto/PycharmProjects/miRNA_reference/DE_benchmark"
input_file <- file.path(project_root, "input_data", "mature_sense_minExpr0_RCadj.mat")
out_root <- file.path(project_root, "multinomial_true_null_simulation",
  "matched_mixture_direction_balance_10_scenarios_10_replicates")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

master_seed <- 20261121L
n_replicates <- 10L
configs <- list(liver = paste0(1:5, "L"), spleen = paste0(1:5, "S"))
scenarios <- data.frame(scenario_id = sprintf("scenario_%02d", 1:10),
  n_up = 1:10, n_down = 19:10, stringsAsFactors = FALSE)
scenarios$scenario <- paste0(scenarios$scenario_id, "_", scenarios$n_up,
  "up_", scenarios$n_down, "down")
altered_percentages <- c(0L, 20L, 40L, 60L, 80L, 100L)

rpm <- function(x) sweep(x, 2L, colSums(x), "/") * 1e6

estimate_kappa <- function(counts, min_mean_rpm = 100) {
  p <- sweep(counts, 2L, colSums(counts), "/")
  q <- rowMeans(p); variance <- apply(p, 1L, var)
  mean_inv_depth <- mean(1 / colSums(counts))
  ratio <- variance / (q * (1 - q))
  keep <- is.finite(ratio) & q * 1e6 >= min_mean_rpm &
    ratio > mean_inv_depth & ratio < .2
  values <- (1 - mean_inv_depth) / (ratio[keep] - mean_inv_depth) - 1
  values <- values[is.finite(values) & values > 0]
  list(kappa = median(values), n_features = length(values),
    mean_inverse_depth = mean_inv_depth)
}

draw_dm_probability <- function(q, kappa) {
  active <- q > 0
  draw <- rgamma(sum(active), shape = kappa * q[active], rate = 1)
  p <- numeric(length(q)); p[active] <- draw / sum(draw); p
}

# Twenty features, two from each of ten abundance strata, selected once per
# tissue and retained across all ten direction-balance scenarios.
select_across_abundance <- function(mean_rpm, n = 20L) {
  eligible <- which(mean_rpm > 100)
  ordered <- eligible[order(log10(mean_rpm[eligible]))]
  bins <- cut(seq_along(ordered), breaks = 10L, labels = FALSE,
    include.lowest = TRUE)
  chosen <- unlist(lapply(split(seq_along(ordered), bins), function(indices) {
    if (length(indices) < 2L) stop("An abundance stratum has fewer than two eligible miRNAs.")
    sample(indices, size = 2L, replace = FALSE)
  }), use.names = FALSE)
  if (length(chosen) != n) stop("Could not select exactly 20 miRNAs.")
  ordered[chosen]
}

# A common log2 offset within a source mouse preserves selected-set probability
# mass. Every unselected miRNA is therefore an exact population null. An
# assignment is accepted only when it retains requested directions in all mice.
choose_effects <- function(selected_probabilities, n_up,
                           abs_min = .5, abs_max = 1,
                           n_trials = 250000L) {
  n <- nrow(selected_probabilities); n_down <- n - n_up
  magnitudes <- seq(abs_min, abs_max, length.out = n)
  best <- NULL; best_score <- Inf
  for (trial in seq_len(n_trials)) {
    raw <- sample(c(rep(1, n_up), rep(-1, n_down))) * sample(magnitudes)
    offsets <- vapply(seq_len(ncol(selected_probabilities)), function(j) {
      log2(sum(selected_probabilities[, j]) /
        sum(selected_probabilities[, j] * 2^raw))
    }, numeric(1))
    applied <- outer(raw, offsets, "+")
    if (all(colSums(applied > 0) == n_up) &&
        all(colSums(applied < 0) == n_down)) {
      score <- max(abs(offsets)) + diff(range(offsets))
      if (score < best_score) {
        best <- list(raw = raw, offsets = offsets, applied = applied)
        best_score <- score
      }
    }
  }
  if (is.null(best)) stop(sprintf(paste0(
    "No mass-conserving %.1f–%.1f log2FC assignment retained %d up and %d down miRNAs in every source mouse."),
    abs_min, abs_max, n_up, n_down))
  best
}

raw <- read.delim(input_file, check.names = FALSE, stringsAsFactors = FALSE)
all_counts <- as.matrix(raw[, -1, drop = FALSE]); storage.mode(all_counts) <- "integer"
rownames(all_counts) <- raw[[1]]
colnames(all_counts) <- sub("_R1|grp1", "", colnames(all_counts), fixed = TRUE)

derived_seed <- function(tissue_index, scenario_up, replicate, stage, attempt = 0L) {
  as.integer(master_seed + tissue_index * 1000000L + scenario_up * 10000L +
    replicate * 100L + stage + attempt)
}

summary_rows <- list(); summary_index <- 0L
for (tissue_index in seq_along(configs)) {
  tissue <- names(configs)[tissue_index]
  mouse_ids <- configs[[tissue]]
  stopifnot(all(mouse_ids %in% colnames(all_counts)))
  observed <- all_counts[, mouse_ids, drop = FALSE]
  base_probability <- sweep(observed, 2L, colSums(observed), "/")
  mean_rpm_pure <- rowMeans(rpm(observed))
  calibration <- estimate_kappa(observed)

  for (scenario_index in seq_len(nrow(scenarios))) {
    scenario <- scenarios[scenario_index, , drop = FALSE]
    for (replicate in seq_len(n_replicates)) {
      # Re-select miRNAs and effects for every tissue/scenario/replicate.
      # Retry only if a random selection cannot support the requested exact
      # direction count under mass conservation in all five mice.
      attempt <- 0L
      effect <- NULL
      while (is.null(effect)) {
        selection_seed <- derived_seed(tissue_index, scenario$n_up, replicate, 1L, attempt)
        effect_seed <- derived_seed(tissue_index, scenario$n_up, replicate, 2L, attempt)
        set.seed(selection_seed)
        selected_index <- select_across_abundance(mean_rpm_pure)
        set.seed(effect_seed)
        effect <- tryCatch(
          choose_effects(base_probability[selected_index, , drop = FALSE], scenario$n_up),
          error = function(e) NULL
        )
        attempt <- attempt + 1L
        if (attempt > 100L) stop("Could not generate a feasible direction assignment after 100 random selections.")
      }
    altered_probability <- base_probability
    for (j in seq_along(mouse_ids)) altered_probability[selected_index, j] <-
      base_probability[selected_index, j] * 2^effect$applied[, j]
    stopifnot(all(abs(colSums(altered_probability) - 1) < 1e-10),
      all(colSums(effect$applied > 0) == scenario$n_up),
      all(colSums(effect$applied < 0) == scenario$n_down),
      all(altered_probability[-selected_index, , drop = FALSE] ==
        base_probability[-selected_index, , drop = FALSE]))

    simulated <- list(); metadata <- list(); sample_number <- 0L
    sampling_seed <- derived_seed(tissue_index, scenario$n_up, replicate, 3L)
    set.seed(sampling_seed)
    for (altered_pct in altered_percentages) for (j in seq_along(mouse_ids)) {
      p_unaltered <- draw_dm_probability(base_probability[, j], calibration$kappa)
      p_altered <- draw_dm_probability(altered_probability[, j], calibration$kappa)
      p_mix <- (1 - altered_pct / 100) * p_unaltered +
        altered_pct / 100 * p_altered
      sample_number <- sample_number + 1L
      sample_name <- paste0("A", altered_pct, "_", mouse_ids[j])
      simulated[[sample_number]] <- as.vector(rmultinom(1L,
        size = colSums(observed)[j], prob = p_mix))
      names(simulated)[sample_number] <- sample_name
      metadata[[sample_number]] <- data.frame(sample = sample_name,
        tissue = tissue, scenario = scenario$scenario, replicate = replicate,
        altered_pct = altered_pct,
        source_mouse = mouse_ids[j], unaltered_component_pct = 100 - altered_pct,
        library_size = colSums(observed)[j], stringsAsFactors = FALSE)
    }
    simulated_counts <- do.call(cbind, simulated); rownames(simulated_counts) <- rownames(observed)
    metadata <- do.call(rbind, metadata)
    stopifnot(identical(metadata$sample, colnames(simulated_counts)))

    selected <- seq_len(nrow(observed)) %in% selected_index
    truth <- data.frame(miRNA = rownames(observed),
      mean_RPM_original_pure_tissue = mean_rpm_pure,
      true_status = ifelse(selected, "positive", "null"),
      selected_for_probability_change = selected, raw_target_log2FC = NA_real_,
      mean_applied_log2FC = NA_real_, stringsAsFactors = FALSE)
    truth$raw_target_log2FC[selected_index] <- effect$raw
    truth$mean_applied_log2FC[selected_index] <- rowMeans(effect$applied)
    scenario_dir <- file.path(out_root, sprintf("replicate_%02d", replicate),
      scenario$scenario, tissue)
    dir.create(scenario_dir, recursive = TRUE, showWarnings = FALSE)
    write.table(cbind(miRNA = rownames(simulated_counts), simulated_counts),
      file.path(scenario_dir, "simulated_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(metadata, file.path(scenario_dir, "simulated_metadata.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(truth, file.path(scenario_dir, "truth_and_effects.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(cbind(miRNA = rownames(observed)[selected_index],
      setNames(as.data.frame(effect$applied), mouse_ids)),
      file.path(scenario_dir, "applied_log2FC_by_mouse.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(data.frame(source_mouse = mouse_ids,
      mass_conserving_log2_offset = effect$offsets),
      file.path(scenario_dir, "mass_conserving_offsets.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(data.frame(master_seed = master_seed, selection_seed = selection_seed,
      effect_seed = effect_seed, sampling_seed = sampling_seed,
      selection_attempt = attempt - 1L, tissue = tissue, scenario = scenario$scenario,
      replicate = replicate,
      n_up = scenario$n_up, n_down = scenario$n_down, effect_abs_min = .5,
      effect_abs_max = 1, kappa = calibration$kappa,
      n_features_for_kappa = calibration$n_features),
      file.path(scenario_dir, "simulation_parameters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    summary_index <- summary_index + 1L
    summary_rows[[summary_index]] <- data.frame(master_seed = master_seed,
      selection_seed = selection_seed, effect_seed = effect_seed,
      sampling_seed = sampling_seed, selection_attempt = attempt - 1L,
      tissue = tissue, replicate = replicate, scenario = scenario$scenario,
      n_up = scenario$n_up, n_down = scenario$n_down,
      kappa = calibration$kappa, n_selected = sum(selected),
      realized_up_each_mouse = paste(colSums(effect$applied > 0), collapse = ","),
      realized_down_each_mouse = paste(colSums(effect$applied < 0), collapse = ","),
      stringsAsFactors = FALSE)
    }
  }
}

summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(out_root, "simulation_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(scenarios, file.path(out_root, "scenario_definitions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(
  "Two hundred matched-mouse, Dirichlet-multinomial simulations: ten independent replicates for each tissue and direction-balance scenario.",
  "Each scenario has five libraries at 0A, 20A, 40A, 60A, 80A and 100A.",
  "For every replicate, tissue, and scenario, 20 miRNAs with mean pure-tissue RPM >100 are randomly selected across ten abundance strata, and effect magnitudes/directions are randomly assigned.",
  "Scenarios span 1/19 through 10/10 up/down selected miRNAs. Probability mass is conserved within selected miRNAs per source mouse, so unselected miRNAs remain exact population nulls.",
  "Raw target effects span 0.5–1.0 log2FC. Dirichlet-multinomial variation is calibrated separately for liver and spleen.",
  "master_seed and the derived selection, effect, and sampling seeds are recorded in simulation_summary.tsv and every simulation_parameters.tsv.",
  "No DE, ROC or AUC analyses are produced by this script."
), file.path(out_root, "README.txt"))
message("Completed direction-balance simulations: ", out_root)
