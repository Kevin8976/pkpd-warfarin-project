
# Warfarin PK/PD Exploratory Modeling Project

## Project Overview

This project explores the pharmacokinetic (PK) and pharmacodynamic (PD) behavior of the classic **warfarin** dataset and develops a progressively more mechanistic PK-PD interpretation workflow. The work began with PK data preparation and base PK model selection, then moved to PD exploration, exploratory PK-PD linking, effect-compartment benchmarking, and finally a turnover-based indirect-response benchmark.

The main goal of the project is not yet to deliver a final regulatory-grade population PK-PD model, but to build a **clear, reproducible, mechanistically reasoned modeling pathway** from exploratory analysis to a credible benchmark PK-PD structure.

## Objectives

The project was designed to answer the following questions:

- Can the PK component of the warfarin dataset be represented by a practical base population PK model?
- What are the dominant temporal features of the PD response?
- Is PD suppression better explained by peak exposure, cumulative exposure, current concentration, delayed effect-site concentration, or turnover dynamics?
- Which mechanistic PK-PD benchmark structure best explains the observed delayed decline-and-recovery response pattern?

## Dataset

The analysis uses the standard warfarin dataset, which contains both PK and PD records.

- PK records were identified using `dvid == "cp"`
- PD records were identified using `dvid == "pca"`

### Derived datasets prepared in this project

- **PK dataset**: 283 rows, 32 subjects
- **PD dataset**: 232 rows, 32 subjects
- **Time-matched PK-PD dataset**: built for direct concentration-effect exploration
- **Indirect-response fit dataset**: built for subject-level benchmark-ready analysis

The extracted PK and PD data contained no missing values in the original filtered response columns, although some later PD rows were outside PK coverage when matching concentration to PD time.


## Analysis Workflow

The project followed a staged modeling workflow:

1. **Load and inspect the original warfarin data**
2. **Prepare PK-only and PD-only datasets**
3. **Develop and compare base PK models**
4. **Explore PD time-course behavior and baseline heterogeneity**
5. **Perform exploratory PK-PD linking using Cmax and AUC proxy**
6. **Evaluate a direct concentration-effect benchmark**
7. **Evaluate an effect-compartment benchmark**
8. **Develop and refine an indirect-response benchmark**
9. **Validate the final benchmark against subject-level PD trajectories**

This progression was intentionally designed to move from descriptive analysis toward increasingly mechanistic interpretation.

## Key Results

The main findings of this project are:

- a practical base PK model was established using a one-compartment oral structure with first-order absorption and elimination
- PD exploration showed a clear decline-and-recovery response pattern with meaningful baseline heterogeneity
- exploratory PK-PD linking suggested that **AUC proxy was more informative than Cmax** for explaining PD suppression
- direct concentration-effect and effect-compartment benchmarks were not sufficient to fully explain the observed delayed PD pattern
- an **indirect-response model with inhibition of response production** emerged as the strongest mechanistic benchmark
- the finalized indirect-response benchmark with `R0 = 96`, `kout = 0.05`, `Imax = 0.98`, and `IC50 = 1.5` provided strong agreement with the observed mean PD profile

These two figures provide a compact visual summary of the project: the PD spaghetti plot shows the core decline-and-recovery behavior in the raw response data, and the final indirect-response benchmark figure shows that a turnover-based mechanistic model can reproduce the mean PD trajectory well.

## Suggested Figures for README

A simple and effective figure layout is shown below.

#### Exploratory PD pattern

![PD spaghetti plot showing decline-and-recovery pattern](results/pd_spaghetti.png)

#### Final indirect-response benchmark

![Final indirect-response benchmark compared with observed mean PD](results/warfarin_final_indirect_response_benchmark.png)


## PK Model Development and Selection

### Overview

To establish a practical base population PK model for the warfarin dataset, three candidate one-compartment oral models were evaluated. All candidate models used first-order absorption and first-order elimination, but differed in optimization strategy and residual error specification.

### Candidate models

Three PK model variants were compared:

- **Model 04**: one-compartment oral PK model with additive residual error and default FOCEi outer optimizer
- **Model 05**: one-compartment oral PK model with additive residual error and `bobyqa` outer optimizer
- **Model 06**: one-compartment oral PK model with proportional residual error and `bobyqa` outer optimizer

### Model comparison

| Model | Error Model | Optimizer | OBJF | AIC | BIC | ka | CL | V | ka %RSE | Key Observation |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| 04 | Additive | Default FOCEi | 439.6604 | 914.9676 | 939.6457 | 0.595 | 0.135 | 7.74 | 41.2 | Base model ran, but ka was unstable and false convergence remained |
| 05 | Additive | FOCEi + bobyqa | 439.5093 | 914.8165 | 939.4946 | 0.580 | 0.135 | 7.71 | 40.6 | Slightly improved fit statistics, but ka stability was not materially improved |
| 06 | Proportional | FOCEi + bobyqa | 474.4905 | 949.7977 | 974.4759 | 0.600 | 0.136 | 8.16 | 17.9 | Markedly improved ka precision and more interpretable parameter behavior |

### Selection rationale

Although Model 06 had worse information criteria than Models 04 and 05, it substantially improved the precision of the absorption parameter (`ka`). In the additive-error models, `ka` remained poorly estimated, with `%RSE` above 40%. Under the proportional-error model, `ka %RSE` decreased to 17.9%, while clearance (`CL`) and volume (`V`) remained stable and well estimated.

This suggests that part of the instability observed in the earlier models was likely related to residual error misspecification rather than the structural model alone.

### Current base PK model

Based on parameter behavior, model interpretability, and GOF diagnostics, **Model 06** was selected as the current practical base PK model for this project:

- one-compartment oral PK model
- first-order absorption
- first-order elimination
- proportional residual error
- FOCEi estimation with `bobyqa` outer optimizer

### Current PK limitations

The selected base model is suitable as a working PK model for the next project stage, but it is not considered final. Several issues remain:

- shrinkage for `ka` is still relatively high
- early absorption-phase residuals suggest some remaining misspecification
- further refinement may be needed for the absorption component or residual model

## PD Exploration and Initial PK-PD Linking

### PD data preparation

After establishing a practical base PK model, the project moved to the pharmacodynamic component of the warfarin dataset. PD-only records were extracted using `dvid == "pca"` and saved as a separate derived dataset for downstream analysis.

The PD dataset contained:

- 32 subjects
- 232 PD observations
- no missing values in the extracted PD data

### Baseline PD exploration

Baseline PD values showed substantial inter-subject variability. Most subjects started with baseline PCA responses close to 80-100, while a small number of subjects had markedly lower baseline values. This indicated that baseline response heterogeneity should be considered when interpreting PD trends and when choosing PD endpoints for exploratory PK-PD analysis.

### PD time-course pattern

The PD scatter plot and subject-level spaghetti plot showed a clear and consistent temporal response pattern:

- PCA response started high at baseline
- PCA dropped rapidly after dosing
- the lowest responses were typically observed around 36-72 hours
- responses gradually recovered afterward

This pattern differed clearly from the PK concentration-time curve. While the PK profiles showed the expected rise-and-fall pattern, the PD profiles showed a decline-and-recovery pattern. This suggests that the pharmacodynamic response is mechanistically distinct from the plasma concentration profile and likely involves delayed system-level effects.

### Normalized PD profiles

To reduce the influence of baseline differences, PD responses were normalized to each subject’s own baseline:

`Normalized PD = PD / Baseline PD`

The normalized spaghetti plot showed that, despite baseline variability, most subjects followed a broadly similar relative response pattern. Most trajectories dropped to roughly 15%-25% of baseline at their lowest point and then gradually recovered over time. A few subjects remained clear outliers, especially those with unusually low baseline values.

### Initial PK-PD linking using Cmax

As a first subject-level exploratory PK-PD analysis, individual `Cmax` values were linked to PD suppression endpoints:

- minimum PCA response
- minimum PCA / baseline PCA

The `Cmax` vs minimum PCA plot showed a generally negative relationship, suggesting that greater peak exposure tends to be associated with stronger PD suppression. However, the relationship became weaker when the PD endpoint was normalized to baseline, indicating that peak concentration alone may not fully explain inter-subject PD differences.

### Initial PK-PD linking using AUC proxy

A second exploratory linking analysis used a subject-level AUC proxy, calculated from observed PK concentrations using the trapezoidal rule.

Compared with Cmax-based linking, the AUC-based analysis showed a clearer negative relationship with both:

- minimum PCA
- normalized minimum PCA

This suggests that cumulative exposure may be a more informative driver of PD suppression than peak concentration alone in this dataset.

### Interpretation

Taken together, the exploratory PK-PD results suggest that:

- warfarin exposure is negatively associated with PCA response
- greater exposure corresponds to stronger PD suppression
- AUC proxy appears more informative than Cmax for explaining PD response
- the delayed timing of PD nadir relative to PK peak supports the idea that the PD response is not instantaneous and may reflect a delayed or turnover-like process

## Effect-Compartment Benchmark Model Plan

### Rationale

The direct concentration-effect benchmark analysis suggested that current plasma concentration alone does not fully explain the observed pharmacodynamic response in the warfarin dataset. Time-matched concentration-effect plots showed substantial variability in response at similar matched concentrations, and the overall relationship did not follow a clean monotonic inhibitory pattern.

In addition, the observed PD nadir occurred substantially later than the PK peak, indicating that the pharmacodynamic effect is delayed relative to plasma exposure. These findings motivated the introduction of an **effect-compartment benchmark model** as the next mechanistic candidate.

### Core idea

The effect-compartment framework assumes that plasma concentration (`C`) does not instantaneously drive the observed effect. Instead, the drug effect is driven by a delayed effect-site concentration (`Ce`), which evolves according to:

`dCe/dt = ke0 (C - Ce)`

where:

- `C` is the plasma concentration
- `Ce` is the effect-site concentration
- `ke0` is the equilibration rate constant between plasma and effect site

This formulation allows the effect-site concentration to lag behind the plasma concentration, which provides a mechanistic explanation for delayed pharmacodynamic response.

### Expected benefit

The effect-compartment benchmark was intended to test whether introducing a delay between plasma concentration and pharmacodynamic effect could better reconcile the following observations from the warfarin dataset:

- PK peak occurs earlier than PD nadir
- direct concentration-effect plots are not well described by a simple inhibitory relationship
- response at similar plasma concentrations varies substantially across time and subjects

### Candidate PD relationship

As a benchmark structure, the delayed effect-site concentration can be linked to PD response using a simple inhibitory Emax-type relationship:

`R(t) = E0 * (1 - (Imax * Ce(t)) / (IC50 + Ce(t)))`

where:

- `R(t)` is the observed PD response
- `E0` is the baseline response
- `Imax` is the maximum inhibitory effect
- `IC50` is the effect-site concentration producing 50% of maximal inhibition

### Effect-compartment conclusion

The effect-compartment benchmark improved the conceptual handling of PK-PD delay, but it did not produce a clean monotonic effect-site concentration-response relationship. This suggested that delayed effect-site equilibration alone was not sufficient to explain the observed warfarin PD pattern and motivated a shift toward a turnover-based indirect-response framework.

## Indirect Response Model Design

The exploratory analyses in this project suggested that neither a simple direct concentration-effect model nor an effect-compartment delay model was sufficient to fully explain the observed PK-PD relationship in the warfarin dataset. Although both concentration-driven and delayed effect-site benchmarks captured parts of the signal, neither produced a clean monotonic relationship consistent with the observed decline-and-recovery PD pattern.

These findings motivated the transition to an **indirect-response PK-PD framework**, in which the observed pharmacodynamic response is modeled as a dynamic system with production and loss processes. A standard turnover formulation is:

`dR/dt = kin - kout * R`

where `R` is the PD response, `kin` is the production rate, and `kout` is the loss rate. Under baseline conditions, the system is at steady state, with baseline response determined by the balance between `kin` and `kout`.

For the warfarin project, the leading mechanistic hypothesis was **inhibition of response production** (Indirect Response Model I), expressed as:

`dR/dt = kin * (1 - (Imax * C) / (IC50 + C)) - kout * R`

This model is a biologically plausible next candidate because it can naturally represent delayed response onset, gradual PD nadir formation, and recovery toward baseline after drug exposure declines.

## Final Indirect-Response Benchmark

Following the earlier PK-only modeling, PD exploration, and benchmark comparisons, the project moved to a mechanistic turnover-based PK-PD benchmark for the warfarin dataset. The earlier exploratory results showed that a simple direct concentration-effect model was not sufficient, and that an effect-compartment delay benchmark improved the conceptual handling of delay but still did not fully explain the observed decline-and-recovery PD behavior. These findings motivated the transition to an indirect-response model with inhibition of response production as the leading mechanistic hypothesis.

### Benchmark structure

The final exploratory benchmark used **Indirect Response Model I**, defined as:

`dR/dt = kin * (1 - (Imax * C) / (IC50 + C)) - kout * R`

where:

- `R` is the PCA response
- `C` is the PK exposure driver
- `kin` is the response production rate
- `kout` is the response loss rate
- `Imax` is the maximum inhibitory effect
- `IC50` is the concentration associated with half-maximal inhibition

Under baseline conditions, the response is assumed to be at steady state:

`R0 = kin / kout`

This structure was chosen because it naturally represents a system that begins near baseline, declines after drug exposure, reaches a delayed nadir, and then gradually recovers as exposure falls.

### Warfarin-specific benchmark driver

To create a warfarin-specific benchmark rather than a purely conceptual simulation, the PK input was built from the observed data by calculating the mean PK concentration at each sampling time across subjects. This typical PK driver was then used to simulate a benchmark PD curve on the same time scale as the observed PD data.

The observed PD comparison curve was defined as the mean PCA response at each PD sampling time.

### Final selected benchmark parameter set

After parameter sensitivity exploration, the best balanced benchmark region was identified and finalized as:

- `R0 = 96`
- `kout = 0.05`
- `Imax = 0.98`
- `IC50 = 1.5`

This parameter set provided the best overall qualitative agreement with the observed mean PD profile among the tested candidates.

### Benchmark performance

The finalized benchmark produced the following summary performance metrics:

- **Mean Absolute Error (MAE): 1.311**
- **Root Mean Squared Error (RMSE): 2.421**

For an exploratory mechanistic benchmark, this level of agreement is strong.

### Interpretation of the final benchmark

The final indirect-response benchmark reproduced the main observed PD features well:

- baseline response near the observed initial PD level
- substantial response decline after early PK exposure
- delayed PD nadir relative to the PK peak
- gradual recovery toward baseline over time

Agreement was especially strong at:

- 48 h
- 72 h
- 96 h
- 120 h

The main remaining mismatch occurred at 24 h, where the simulated response was somewhat lower than the observed mean PD. This suggests that the benchmark may still produce a slightly stronger early decline than the observed average profile. However, the overall time-course shape and the mid-to-late recovery pattern were captured very well.

### Why this benchmark matters

This result is important because it provides a mechanistically coherent explanation for the observed warfarin PK-PD relationship:

- PK peaks early
- PD suppression continues to deepen after the PK peak
- PD recovery occurs gradually as exposure declines

These features are difficult to explain using a direct effect model alone, and were not fully captured by the effect-compartment benchmark. In contrast, the indirect-response structure reproduced them naturally.

### Current modeling conclusion

At the current stage of the project, the evidence supports the following conclusion:

> A turnover-based PK-PD framework with inhibition of response production is the most appropriate mechanistic benchmark explored so far for the warfarin dataset. The finalized benchmark parameter region provides strong qualitative and near-quantitative agreement with the observed mean PD trajectory and substantially outperforms the earlier direct-effect and effect-compartment benchmark approaches.

### Current limitation

This benchmark is still an exploratory mechanistic benchmark, not yet a full formal population PK-PD fit. In particular:

- it uses a typical observed PK driver rather than individual fitted PK trajectories
- it compares against mean PD rather than fitting all subject-level PD observations jointly
- inter-individual variability and covariate effects are not yet included

These limitations are acceptable at the current project stage because the goal here was to identify the most plausible mechanistic structure before moving to more formal estimation.

## Repository Structure

A recommended project structure for this repository is:

```text
pkpd-warfarin-project/
├── data/
│   ├── raw/
│   └── derived/
├── results/
├── scripts/
├── README.md
└── .gitignore
```

### Folder roles

- **data/raw/**: original source data used in the project
- **data/derived/**: cleaned, filtered, merged, or benchmark-ready datasets
- **results/**: generated figures, summary tables, model comparisons, and benchmark outputs
- **scripts/**: reproducible R scripts for data preparation, visualization, modeling, and benchmark analysis

### Current script workflow

- `01_load_data.R`: load and inspect the original warfarin dataset
- `02_plot_warfarin_data.R`: create initial exploratory PK and PD plots
- `03_prepare_pk_data.R`: prepare PK-only data and subject summaries
- `04_base_pk_model.R`: fit the initial base PK model
- `05_refine_base_pk_model.R`: refine the base PK model and compare optimization behavior
- `06_base_pk_model_prop_error.R`: evaluate a proportional-error PK benchmark
- `07_plot_gof_base_pk_model.R`: generate goodness-of-fit plots for the selected PK benchmark
- `08_compare_pk_models.R`: compare candidate PK models and summarize parameter behavior
- `10_prepare_pd_data.R`: prepare PD-only data and baseline summaries
- `11_plot_pd_data.R`: generate exploratory PD plots, including baseline-normalized views
- `12_explore_pk_pd_link.R`: explore subject-level PK-PD relationships using Cmax and minimum PCA response
- `13_explore_auc_pk_pd_link.R`: extend exploratory PK-PD linking using AUC-based exposure summaries
- `14_prepare_time_matched_pkpd_data.R`: create time-matched PK-PD datasets for direct concentration-effect exploration
- `15_plot_direct_pkpd_relationship.R`: evaluate direct concentration-effect benchmark relationships
- `16_effect_compartment_concept_and_simulation.R`: illustrate the concept of delayed effect-site concentration
- `19_explore_effect_site_pkpd_relationship.R`: explore an effect-compartment benchmark using matched effect-site concentration
- `22_indirect_response_model_concept_simulation.R`: simulate a turnover-based indirect-response model conceptually
- `23_indirect_response_warfarin_benchmark_simulation.R`: apply the indirect-response idea using a warfarin-specific typical PK driver
- `24_indirect_response_parameter_sensitivity.R`: compare candidate indirect-response parameter regions
- `25_indirect_response_benchmark_finalize.R`: finalize the selected indirect-response benchmark and summarize benchmark performance
- `26_prepare_indirect_response_fit_data.R`: prepare subject-level benchmark-ready data for future indirect-response fitting
- `27_plot_indirect_response_benchmark_vs_subjects.R`: first subject-level benchmark overlay
- `27b_plot_indirect_response_benchmark_vs_subjects_fixed.R`: corrected subject-level overlay using the full PK grid


## Requirements

This project was developed in **R** and primarily uses the following packages:

- `ggplot2` for plotting
- `nlmixr2` for PK model fitting
- `nlmixr2est` for estimation backend support
- `nlmixr2plot` for diagnostic plotting
- `nlmixr2data` for the warfarin dataset
- `rxode2` for differential equation-based model support
- `lotri` for variance-covariance structures

Depending on your local R environment, you may also need standard base or recommended packages that are installed automatically with R.

### Install required packages

```r
install.packages(c(
  "ggplot2",
  "nlmixr2",
  "nlmixr2est",
  "nlmixr2plot",
  "nlmixr2data",
  "rxode2",
  "lotri"
))
```

### Notes

- PK model scripts using `nlmixr2` and `rxode2` may require a working local compiler toolchain.
- On macOS, make sure Xcode Command Line Tools and `gfortran` are installed if compilation problems occur.
- Some scripts are exploratory and do not require all packages, but the full workflow does.

## How to Reproduce

A practical reproduction path is:

1. run the PK preparation and PK-model scripts (`01`-`08`)
2. run the PD preparation and exploratory scripts (`10`-`16`)
3. run the indirect-response benchmark workflow (`22`-`27b`)
4. inspect figures and summary tables in the `results/` folder

Because the project was built incrementally, scripts are intended to be run approximately in numerical order.

## Quick Start

A minimal reproduction path for the current benchmark workflow is:

```r
source("scripts/01_load_data.R")
source("scripts/03_prepare_pk_data.R")
source("scripts/10_prepare_pd_data.R")
source("scripts/25_indirect_response_benchmark_finalize.R")
```

For the full project workflow, run the scripts in approximate numerical order and inspect the generated outputs in the `results/` folder.

If starting from the mechanistic benchmark stage only, the most relevant scripts are:

- `22_indirect_response_model_concept_simulation.R`
- `23_indirect_response_warfarin_benchmark_simulation.R`
- `24_indirect_response_parameter_sensitivity.R`
- `25_indirect_response_benchmark_finalize.R`
- `27b_plot_indirect_response_benchmark_vs_subjects_fixed.R`

## Project Status

This project has progressed from exploratory PK/PD data preparation to a mechanistically informed PK-PD benchmark for the warfarin dataset.

Completed work includes:

- loading and cleaning the warfarin PK/PD dataset
- separating PK and PD records into derived analysis datasets
- exploratory visualization of PK and PD behavior
- baseline-normalized PD exploration
- base PK model development and comparison
- subject-level PK-PD linking using Cmax and AUC proxy
- time-matched direct concentration-effect benchmark analysis
- effect-compartment delay benchmark exploration
- indirect-response concept simulation
- warfarin-specific indirect-response benchmark development and refinement
- subject-level benchmark validation

At the current stage, the strongest mechanistic candidate is an **indirect-response model with inhibition of response production**, which provided strong qualitative and near-quantitative agreement with the observed mean PD profile.


## Future Work

Potential next steps for this project include:

- replacing the typical observed PK driver with model-based or subject-specific PK trajectories
- extending the indirect-response benchmark to a subject-level PK-PD implementation
- evaluating between-subject variability in turnover and drug-effect parameters
- testing whether baseline variability should be modeled explicitly rather than only explored descriptively
- comparing indirect-response model variants, including alternative turnover structures if needed
- adding formal diagnostic outputs and fit-comparison workflows for a more complete PK-PD modeling package

Overall, the project now provides a strong exploratory and mechanistic foundation for a more formal population PK-PD modeling workflow.

## V2 Interim Subject-Level Variability Findings

V2 extended the indirect-response benchmark from the mean PD profile to the subject level using fine-grid simulation. Three representative subjects (`ID_29`, `ID_24`, and `ID_04`) were examined in detail. The subject-level results showed that the population-like benchmark was not the preferred explanation for any of the three subjects.

In both `ID_29` and `ID_24`, better fits were obtained with stronger inhibition and slightly slower recovery than the population-like benchmark. In the more extreme suppression case `ID_04`, the same overall direction still applied, but an even deeper inhibition profile was required. These findings suggest that individual variability in the warfarin PD response may be driven mainly by differences in inhibition depth, with smaller but potentially meaningful differences in recovery dynamics.

![V2 subject-level parameter comparison](results/v2_interim_subject_parameter_comparison.png)

![Observed suppression depth vs selected IC50](results/v2_interim_suppression_depth_vs_ic50.png)



V2 Interim Subject-Level Variability Summary

After establishing a population-level indirect-response benchmark in V1, V2 extended the analysis to the individual-subject level using fine-grid simulation and subject-specific exploratory tuning. Three representative subjects were examined in detail: two standard cases (ID_29 and ID_24) and one more extreme suppression case (ID_04).

A key technical finding was that coarse time-step simulation could substantially distort early-phase PD behavior. In ID_29, switching from coarse-grid to fine-grid simulation dramatically improved the fit, especially at 24 h, showing that part of the early mismatch was numerical rather than structural. This supported continued use of the indirect-response framework while shifting attention toward subject-level parameter variability.

Across the three checked subjects, the population-like benchmark was not the preferred explanation for any subject. Instead, all three subjects favored stronger drug-driven inhibition than the population-like benchmark. In the two standard cases (ID_29 and ID_24), the best-performing direction was a combination of stronger inhibition and slightly slower recovery, with selected parameter values of approximately kout = 0.055, Imax = 0.995, and IC50 = 0.9. In the more extreme case (ID_04), the same overall direction still held, but an even stronger inhibition profile was needed, with Imax = 0.999 and IC50 = 0.7.

These results suggest that subject-level variability in the warfarin PD response may be expressed primarily along an inhibition-depth axis, with modest additional variability in recovery speed. In other words, the current V2 evidence supports a consistent mechanistic pattern: relative to the population-like benchmark, multiple subjects are better explained by deeper suppression, and some subjects—especially more extreme responders—may require even stronger effective inhibition.

At this stage, V2 remains exploratory rather than a formal mixed-effects population PK/PD fit. However, it has already provided an important bridge between the V1 mean-profile benchmark and future subject-level or population-with-variability modeling. The current findings support the idea that the indirect-response structure remains mechanistically appropriate, while parameter variability—especially in Imax, IC50, and to a lesser extent kout—is likely necessary to explain subject-to-subject differences.
