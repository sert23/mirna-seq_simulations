#!/usr/bin/env Rscript
# Reproducible known-truth DE benchmark for independent direction-balance simulations.
# Usage: Rscript benchmark_10_replicates_by_imbalance.R --replicate=1
#        Rscript benchmark_10_replicates_by_imbalance.R --replicate=all
#        Rscript benchmark_10_replicates_by_imbalance.R --summarize

suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(ggplot2)
})

project_root <- "/Users/ernesto/PycharmProjects/miRNA_reference/DE_benchmark"
simulation_root <- file.path(project_root, "multinomial_true_null_simulation",
  "matched_mixture_direction_balance_10_scenarios_10_replicates")
output_root <- file.path(simulation_root,
  "benchmark_all_15_pairwise_AUC_by_imbalance_10_replicates")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

method_order <- c("t-test", "Wilcoxon", "edgeR-v2", "edgeR-v4", "DESeq2",
  "limma-voom", "limma-voomLmFit")
method_labels <- c(
  "t-test" = "t-test (RPM)", "Wilcoxon" = "Wilcoxon (RPM)",
  "edgeR-v2" = "edgeR (v2, TMM)", "edgeR-v4" = "edgeR (v4, TMM)",
  "DESeq2" = "DESeq2 (poscounts)", "limma-voom" = "limma (voom, TMM)",
  "limma-voomLmFit" = "limma (voomLmFit, TMM)"
)
method_colours <- c("t-test" = "#56B4E9", "Wilcoxon" = "#0072B2",
  "edgeR-v2" = "#999999", "edgeR-v4" = "#4D4D4D", "DESeq2" = "#CC79A7",
  "limma-voom" = "#009E73", "limma-voomLmFit" = "#E69F00")
method_shapes <- c("t-test" = 16, "Wilcoxon" = 17, "edgeR-v2" = 15,
  "edgeR-v4" = 16, "DESeq2" = 17, "limma-voom" = 15, "limma-voomLmFit" = 16)
method_linetypes <- c("t-test" = "solid", "Wilcoxon" = "dashed",
  "edgeR-v2" = "dotted", "edgeR-v4" = "dotdash", "DESeq2" = "solid",
  "limma-voom" = "dashed", "limma-voomLmFit" = "dotted")

rpm <- function(x) sweep(x, 2L, colSums(x), "/") * 1e6
make_result <- function(ids, average, log2fc, pvalue, method, comparison) {
  pvalue <- as.numeric(pvalue)
  data.frame(miRNA = ids, average = as.numeric(average), log2FC = as.numeric(log2fc),
    pval = pvalue, padj = p.adjust(pvalue, method = "BH"), comparison = comparison,
    DE_method = method, parameters = "default", stringsAsFactors = FALSE)
}

run_methods <- function(count_matrix, group, comparison) {
  group <- factor(group, levels = levels(group))
  g1 <- group == levels(group)[1]; g2 <- group == levels(group)[2]
  rpm_matrix <- rpm(count_matrix)
  logfc_rpm <- log2(rowMeans(rpm_matrix[, g2, drop = FALSE]) + 1) -
    log2(rowMeans(rpm_matrix[, g1, drop = FALSE]) + 1)
  out <- list()
  out[["t-test"]] <- make_result(rownames(rpm_matrix), rowMeans(rpm_matrix), logfc_rpm,
    apply(rpm_matrix, 1L, function(x) tryCatch(t.test(x[g2], x[g1])$p.value,
      error = function(e) NA_real_)), "t-test", comparison)
  out[["Wilcoxon"]] <- make_result(rownames(rpm_matrix), rowMeans(rpm_matrix), logfc_rpm,
    apply(rpm_matrix, 1L, function(x) suppressWarnings(tryCatch(wilcox.test(x[g2], x[g1])$p.value,
      error = function(e) NA_real_))), "Wilcoxon", comparison)

  # edgeR-v2 is intentionally TMM-normalized before common dispersion/exactTest.
  dge2 <- calcNormFactors(DGEList(counts = count_matrix, group = group))
  dge2 <- estimateCommonDisp(dge2)
  tab2 <- topTags(exactTest(dge2), n = Inf, sort.by = "none")$table
  out[["edgeR-v2"]] <- make_result(rownames(tab2), rowMeans(cpm(dge2, log = TRUE))[rownames(tab2)],
    tab2$logFC, tab2$PValue, "edgeR-v2", comparison)

  dge4 <- calcNormFactors(DGEList(counts = count_matrix, group = group))
  fit4 <- glmQLFit(dge4, model.matrix(~group), robust = TRUE)
  tab4 <- topTags(glmQLFTest(fit4, contrast = c(0, 1)), n = Inf, sort.by = "none")$table
  out[["edgeR-v4"]] <- make_result(rownames(tab4), rowMeans(cpm(dge4, log = TRUE))[rownames(tab4)],
    tab4$logFC, tab4$PValue, "edgeR-v4", comparison)

  dds <- DESeqDataSetFromMatrix(countData = count_matrix,
    colData = data.frame(group = group, row.names = colnames(count_matrix)), design = ~group)
  dds <- DESeq(dds, test = "LRT", fitType = "local", sfType = "poscounts", reduced = ~1,
    quiet = TRUE)
  tabd <- results(dds, contrast = c("group", levels(group)[2], levels(group)[1]))
  out[["DESeq2"]] <- make_result(rownames(tabd), rowMeans(log2(counts(dds, normalized = TRUE) + 1)),
    tabd$log2FoldChange, tabd$pvalue, "DESeq2", comparison)

  dgel <- calcNormFactors(DGEList(counts = count_matrix, group = group))
  design <- model.matrix(~group)
  v <- voom(dgel, design, plot = FALSE)
  tabv <- topTable(eBayes(lmFit(v, design)), coef = 2, number = Inf, sort.by = "none")
  out[["limma-voom"]] <- make_result(rownames(tabv), rowMeans(v$E)[rownames(tabv)],
    tabv$logFC, tabv$P.Value, "limma-voom", comparison)
  fitvlm <- eBayes(voomLmFit(dgel, design = design, sample.weights = TRUE))
  tabvlm <- topTable(fitvlm, coef = 2, number = Inf, sort.by = "none")
  out[["limma-voomLmFit"]] <- make_result(rownames(tabvlm), fitvlm$Amean[rownames(tabvlm)],
    tabvlm$logFC, tabvlm$P.Value, "limma-voomLmFit", comparison)
  out
}

make_roc <- function(x) {
  p <- pmin(pmax(replace(x$pval, !is.finite(x$pval), 1), 0), 1)
  pos <- x$true_status == "positive"
  tally <- aggregate(cbind(tp = as.integer(pos), fp = as.integer(!pos)) ~ p,
    data.frame(p = p, pos = pos), sum)
  tally <- tally[order(tally$p), , drop = FALSE]
  data.frame(FPR = c(0, cumsum(tally$fp) / sum(!pos)),
    TPR = c(0, cumsum(tally$tp) / sum(pos)))
}
auc <- function(roc) sum(diff(roc$FPR) * (head(roc$TPR, -1) + tail(roc$TPR, -1)) / 2)

scenarios <- read.delim(file.path(simulation_root, "scenario_definitions.tsv"), stringsAsFactors = FALSE)
scenario_order <- scenarios$scenario[order(-scenarios$n_up)]
fractions <- c(0L, 20L, 40L, 60L, 80L, 100L)
pairs <- t(combn(fractions, 2L))
pair_info <- data.frame(low = pairs[, 1], high = pairs[, 2])
pair_info$difference <- pair_info$high - pair_info$low
pair_info$comparison <- paste0(pair_info$low, "A_vs_", pair_info$high, "A")
pair_info <- pair_info[order(-pair_info$difference, pair_info$low), , drop = FALSE]
pair_info$facet_label <- paste0(pair_info$comparison, "\nΔ = ", pair_info$difference, " percentage points")
pair_order <- pair_info$comparison
imbalance_levels <- paste0(rev(1:10), " up / ", rev(19:10), " down")

format_auc <- function(x) {
  x$scenario <- factor(x$scenario, levels = scenario_order)
  x$comparison <- factor(x$comparison, levels = pair_order)
  x$Method <- factor(x$Method, levels = method_order)
  x$imbalance <- factor(paste0(x$n_up, " up / ", x$n_down, " down"), levels = imbalance_levels)
  x
}
plot_auc <- function(plot_data, tissue, filename, title, subtitle) {
  facet_labels <- setNames(pair_info$facet_label, pair_info$comparison)
  g <- ggplot(plot_data, aes(imbalance, AUC, colour = Method, shape = Method,
    linetype = Method, group = Method)) +
    geom_hline(yintercept = .5, colour = "grey55", linetype = 2) +
    geom_line(linewidth = .65) + geom_point(size = 1.6) +
    facet_wrap(~comparison, ncol = 5, labeller = labeller(comparison = facet_labels)) +
    scale_colour_manual(values = method_colours, labels = method_labels, name = NULL) +
    scale_shape_manual(values = method_shapes, labels = method_labels, name = NULL) +
    scale_linetype_manual(values = method_linetypes, labels = method_labels, name = NULL) +
    coord_cartesian(ylim = c(.4, 1.02)) + theme_bw(base_size = 10) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7),
      axis.text.y = element_text(size = 8), strip.text = element_text(size = 8),
      legend.position = "bottom") +
    labs(title = paste(title, ":", tissue, "simulations"), subtitle = subtitle,
      x = "Direction balance among 20 altered miRNAs", y = "AUC")
  ggsave(filename, g, width = 22, height = 13, dpi = 260)
}

benchmark_replicate <- function(replicate) {
  replicate_label <- sprintf("replicate_%02d", replicate)
  replicate_input <- file.path(simulation_root, replicate_label)
  replicate_output <- file.path(output_root, replicate_label)
  dir.create(replicate_output, recursive = TRUE, showWarnings = FALSE)
  all_auc <- list(); i <- 0L
  for (tissue in c("liver", "spleen")) for (s in seq_len(nrow(scenarios))) {
    scenario <- scenarios[s, , drop = FALSE]
    input_dir <- file.path(replicate_input, scenario$scenario, tissue)
    tissue_output <- file.path(replicate_output, scenario$scenario, tissue)
    dir.create(tissue_output, recursive = TRUE, showWarnings = FALSE)
    counts_mat <- as.matrix(read.delim(file.path(input_dir, "simulated_counts.tsv"),
      check.names = FALSE, row.names = 1)); storage.mode(counts_mat) <- "integer"
    metadata <- read.delim(file.path(input_dir, "simulated_metadata.tsv"), stringsAsFactors = FALSE)
    metadata <- metadata[match(colnames(counts_mat), metadata$sample), , drop = FALSE]
    truth <- read.delim(file.path(input_dir, "truth_and_effects.tsv"), stringsAsFactors = FALSE)
    truth <- truth[match(rownames(counts_mat), truth$miRNA), , drop = FALSE]
    truth$mean_RPM_all_30_simulated_libraries <- rowMeans(rpm(counts_mat))
    truth$eligible_for_ROC_AUC <- truth$mean_RPM_all_30_simulated_libraries > 100
    truth_roc <- truth[truth$eligible_for_ROC_AUC, c("miRNA", "true_status"), drop = FALSE]
    stopifnot(sum(truth_roc$true_status == "positive") > 0L, sum(truth_roc$true_status == "null") > 0L)
    write.table(truth, file.path(tissue_output, "truth_with_ROC_AUC_universe.tsv"),
      sep = "\t", quote = FALSE, row.names = FALSE)
    for (p in seq_len(nrow(pair_info))) {
      pair <- pair_info[p, , drop = FALSE]; comparison <- pair$comparison
      comparison_output <- file.path(tissue_output, comparison)
      dir.create(comparison_output, recursive = TRUE, showWarnings = FALSE)
      keep <- metadata$altered_pct %in% c(pair$low, pair$high)
      group <- factor(paste0(metadata$altered_pct[keep], "A"),
        levels = c(paste0(pair$low, "A"), paste0(pair$high, "A")))
      results <- run_methods(counts_mat[, metadata$sample[keep], drop = FALSE], group, comparison)
      for (method in method_order) {
        result <- merge(results[[method]], truth_roc, by = "miRNA", all = FALSE, sort = FALSE)
        result <- result[match(truth_roc$miRNA, result$miRNA), , drop = FALSE]
        stopifnot(identical(result$miRNA, truth_roc$miRNA))
        write.table(result, file.path(comparison_output, paste0(method, "_", comparison, ".tsv")),
          sep = "\t", quote = FALSE, row.names = FALSE)
        i <- i + 1L
        all_auc[[i]] <- data.frame(replicate = replicate, tissue = tissue, scenario = scenario$scenario,
          comparison = comparison, difference = pair$difference, n_up = scenario$n_up,
          n_down = scenario$n_down, Method = method, AUC = auc(make_roc(result)),
          n_eligible = nrow(truth_roc), n_true_positive = sum(truth_roc$true_status == "positive"),
          n_true_null = sum(truth_roc$true_status == "null"), stringsAsFactors = FALSE)
      }
    }
  }
  table <- format_auc(do.call(rbind, all_auc))
  write.table(table, file.path(replicate_output, "AUC_all_15_pairwise_all_direction_balances.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(unique(table[, c("replicate", "tissue", "scenario", "n_up", "n_down", "n_eligible",
    "n_true_positive", "n_true_null")]), file.path(replicate_output, "ROC_AUC_universe_summary.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  for (tissue in c("liver", "spleen"))
    plot_auc(table[table$tissue == tissue, , drop = FALSE], tissue,
      file.path(replicate_output, paste0("AUC_by_imbalance_all_15_comparisons_", tissue, ".png")),
      paste("AUC versus DE-direction imbalance (independent replicate", replicate, ")"),
      "All 15 comparisons are ordered by decreasing altered-fraction separation.")
  message("Completed benchmark for ", replicate_label)
}

summarize_replicates <- function() {
  files <- file.path(output_root, sprintf("replicate_%02d", 1:10),
    "AUC_all_15_pairwise_all_direction_balances.tsv")
  if (!all(file.exists(files))) stop("Not all 10 replicate AUC tables exist; cannot compute the mean.")
  all_auc <- do.call(rbind, lapply(files, read.delim, stringsAsFactors = FALSE))
  all_auc <- format_auc(all_auc)
  write.table(all_auc, file.path(output_root, "AUC_all_replicates_long.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  keys <- c("tissue", "scenario", "comparison", "difference", "n_up", "n_down", "Method")
  mean_auc <- aggregate(all_auc$AUC, all_auc[keys], function(x) c(mean = mean(x), sd = sd(x), n = length(x)))
  mean_auc <- cbind(mean_auc[keys], as.data.frame(mean_auc$x)); names(mean_auc)[8:10] <- c("AUC", "AUC_sd", "n_replicates")
  mean_auc <- format_auc(mean_auc)
  write.table(mean_auc, file.path(output_root, "AUC_mean_sd_across_10_independent_replicates.tsv"),
    sep = "\t", quote = FALSE, row.names = FALSE)
  for (tissue in c("liver", "spleen"))
    plot_auc(mean_auc[mean_auc$tissue == tissue, , drop = FALSE], tissue,
      file.path(output_root, paste0("AUC_mean_by_imbalance_all_15_comparisons_", tissue, ".png")),
      "Mean AUC across 10 independent simulations",
      "Each point is the arithmetic mean AUC across 10 independently selected/effected/sampled datasets; comparisons are ordered by decreasing altered-fraction separation.")
  writeLines(c(
    "Each replicate independently redraws selected miRNAs, log2FC magnitudes/directions, Dirichlet-multinomial probabilities and count sampling.",
    "Simulation seeds are recorded in simulation_summary.tsv and each simulation_parameters.tsv.",
    "ROC/AUC uses raw p-value ranking and a fixed, replicate-specific universe of miRNAs with mean RPM >100 across all 30 libraries in a tissue/scenario.",
    "Selected miRNAs are positives; every other eligible miRNA is a null. No p-value or fold-change threshold is applied before ROC/AUC."
  ), file.path(output_root, "README.txt"))
  message("Completed 10-replicate summary: ", output_root)
}

args <- commandArgs(trailingOnly = TRUE)
if ("--summarize" %in% args) summarize_replicates() else {
  target <- sub("^--replicate=", "", args[grepl("^--replicate=", args)])
  if (!length(target)) stop("Use --replicate=1..10, --replicate=all, or --summarize.")
  if (target == "all") { for (r in 1:10) benchmark_replicate(r); summarize_replicates() }
  else { r <- as.integer(target); if (is.na(r) || r < 1L || r > 10L) stop("replicate must be 1..10"); benchmark_replicate(r) }
}
