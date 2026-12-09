# model_cell_correctness

Nextflow pipeline that asks: *what predicts whether a cell's annotation is correct?*
A binomial mixed-effects model is fit per organism to per-cell prediction data from
an upstream annotation benchmarking run, using QC features as fixed effects and
study as a random intercept.

## Methods

**Input.** Per-(study, sample) cell-level prediction TSVs from
`nextflow_eval_pipeline/2024-07-01/{homo_sapiens_new,mus_musculus}/100/dataset_id/SCT/gap_false/ref_500/cutoff_0/scvi/`.
Each query cell is annotated using an scVI-based label-transfer classifier
against a 500-cell reference; ground truth comes from the curated reference
labels mapped to the same hierarchy. 100 cells are subsampled per (study,
sample, reference) prior to modeling.

**Outcome.** `correct_<key>` (boolean) at each level of the cell-type hierarchy
(`subclass / class / family / global`), formed by comparing the predicted label
to the true label after granularity promotion via the census mapping file.

**Model.** A binomial GLMM is fit per `ref_key` and per doublet variable:

    correct_<key> ~ ribo_outlier + mito_outlier + hb_outlier
                  + counts_outlier + genes_outlier + umi_outlier
                  + predicted_doublet
                  + (1 | study)

Outliers are per-cell binary flags from scanpy QC (`is_outlier` over
log-counts, log-genes, and MAD thresholds on `pct_counts_{mito,ribo,hb}`).
The random intercept on `study` absorbs baseline-correctness heterogeneity
across the nine human and seven mouse studies. The model is fit with
`lme4::glmer` via direct rpy2, with Wald 95% CIs on coefficients.

## Results

Binary-predictor coefficients at the subclass level
(`figures/binary_qc_coefficients_human_vs_mouse_subclass.png`):

| term              | human (log-odds) | mouse (log-odds) |
|-------------------|-----------------:|-----------------:|
| (Intercept)       | **3.33**         | **1.55**         |
| sd(study)         | 1.61             | 0.67             |
| ribo_outlier      | **-1.21**        | **-1.82**        |
| mito_outlier      | -0.03            | +0.09            |
| hb_outlier        | **+0.17**        | +0.07            |
| counts_outlier    | **-1.05**        | **-2.22**        |
| genes_outlier     | +0.14            | **-3.69**        |
| umi_outlier       | -0.59            | +1.01            |
| predicted_doublet | **-0.54**        | **-0.72**        |

Bold = p < 0.05 (Wald). Coefficients are log-odds of being correctly annotated.

Three patterns:

1. **Robust negative predictors of correctness in both organisms**:
   `ribo_outlier`, `counts_outlier`, and `predicted_doublet`. Cells with
   ribosomal-percentage outliers, low total counts, or scrublet-flagged
   doublets are consistently harder to annotate correctly.

2. **Cross-organism discordance**: `genes_outlier` is strongly negative in
   mouse but essentially null in human (wide CI, point estimate slightly
   positive). `hb_outlier` is positive and significant in human only.
   `mito_outlier` is near zero in both, which is unexpected if dying or
   stressed cells were expected to mis-annotate.

3. **Heterogeneity across studies**: `sd(study)` is roughly 2.4× larger in
   human than mouse (1.61 vs 0.67 log-odds), reflecting that per-study
   correctness rates span ~42–99% in the human queries but a tighter range
   in mouse. The high human baseline intercept (3.33) is therefore a
   cohort average masking substantial across-study variation.

Per-cell-type fits and the `class / family` panels are produced by the same
pipeline but are not shown here.

## Running

See `CLAUDE.md` for full architecture and re-run instructions. Briefly:

```bash
nextflow run model-cells.nf -params-file params.mm.json   # mouse
nextflow run model-cells.nf -params-file params.hs.json   # human
```

Override `--method`, `--cutoff`, `--reference`, etc. on the command line.
