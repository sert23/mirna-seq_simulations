# miRNA-seq simulations

Seeded three-factor liver and spleen miRNA-seq simulation and differential-expression benchmark. The simulation varies the number of altered miRNAs, their combined read share and the fraction upregulated. It creates five replicate simulations per condition and six matched mixture groups.

The code originates from the three-factor simulation iteration. The required raw count matrix is not included. Supply it at `input_data/mature_sense_minExpr0_RCadj.mat` under the directory specified by `MIRNA_PROJECT`. Its sample column names must match the original dataset. The sample-specific library sizes and Dirichlet calibration are derived from that matrix.

Run commands from the repository root using R 4.4 with DESeq2, edgeR, limma and ggplot2 installed. Python requires pandas.

```sh
export MIRNA_PROJECT=/path/to/DE_benchmark
Rscript simulate.R
bash run_background.sh
Rscript model_log2fc_histograms.R
python3 summarize_read_shares.py
```

The benchmark script sources the function definitions in the two earlier-iteration R scripts included here. Simulations use seeded L'Ecuyer-CMRG streams and write to `results/`. The DE benchmark writes to `DE_results/`, and its final aggregation writes scores and summary tables in the working directory. Benchmark execution can be resumed using its completion markers. Histogram generation uses saved simulation results.

The analysis computes directional AUC using features with mean RPM >100 across all 30 libraries. The library size of each simulated mouse is fixed at its original pure-sample depth. The actual simulated counts and benchmark results are not included.
