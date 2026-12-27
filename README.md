# Survival and Multi-State Analysis of a Phase 3 Lung Cancer Trial

Does atezolizumab extend survival compared with docetaxel in previously treated non-small-cell lung
cancer, and at which point of the disease does the difference appear? An analysis in R of 850
randomized patients with Kaplan-Meier, Cox, Weibull and multi-state models.

Individual case study for the **Advanced Health Data Analysis** course, MSc in Health Data Science (URV).

## Key results

![Kaplan-Meier curves of overall and progression-free survival by treatment arm](figures/kaplan_meier.png)

| | Atezolizumab (n = 425) | Docetaxel (n = 425) | Adjusted hazard ratio (95% CI) |
|---|---|---|---|
| Median overall survival | 13.8 months | 9.6 months | 0.71 (0.60–0.83) |
| Median progression-free survival | 2.8 months | 4.0 months | 0.92 (0.80–1.06) |

- **Overall survival** was longer with atezolizumab. ECOG 1, squamous histology and more metastatic
  sites were associated with shorter survival.
- **Progression-free survival:** the curves cross at around 6 months. The proportional hazards
  assumption fails for treatment (Schoenfeld test, p < 0.001), so the hazard ratio of 0.92 is an average that
  hides an early disadvantage and a later advantage.
- **Multi-state model:** the survival benefit does not come from delaying progression. It appears in
  the two transitions that end in death:

| Transition | Events | Adjusted hazard ratio, atezolizumab vs. docetaxel (95% CI) |
|---|---|---|
| On study → Progression | 622 | 1.07 (0.91–1.26) |
| On study → Death | 133 | 0.42 (0.29–0.61) |
| Progression → Death | 436 | 0.82 (0.68–1.00) |

![Probability of being on study, alive after progression, or dead, by treatment arm](figures/state_probabilities.png)

Hazard ratios are adjusted for age, sex, histology, ECOG, smoking history and number of metastatic sites.
All tables are in [`results/`](results).

## Methods

1. **Endpoints:** the data mark progression and death separately. Progression-free survival counts
   either one as an event. Counting progression alone would treat 133 deaths as censored.
2. **Kaplan-Meier:** median survival by treatment, sex, histology, ECOG and smoking history.
3. **Cox models**, with Schoenfeld residual tests of proportional hazards.
4. **Weibull models**, reported as time ratios and hazard ratios.
5. **Multi-state model** (`mstate`) with three states: on study, progression, and death. Transition-specific
   Cox models compare the arms, and Aalen-Johansen estimates give the probability of each state over time.

## Check against the published trial

The course handout does not name the trial, but the sample size, baseline counts and number of deaths match
the published primary analysis of **OAK** (NCT02008227; Rittmeyer et al., 2017). The results agree too:

| | This analysis | Published |
|---|---|---|
| Median overall survival (months) | 13.8 vs. 9.6 | 13.8 vs. 9.6 |
| Overall survival, hazard ratio | 0.73 (0.62–0.86), unadjusted | 0.73 (0.62–0.87), stratified |
| Progression-free survival events | 380 vs. 375 | 380 vs. 375 |
| Median progression-free survival (months) | 2.8 vs. 4.0 | 2.8 vs. 4.0 |

## Limitations

- **Hazard ratios that change over time:** besides treatment in progression-free survival, the assumption fails for
  ECOG in both endpoints and for treatment in the On study → Death transition. The Weibull model makes the same assumption, so
  its treatment effect on progression-free survival should not be read on its own.
- **After progression, the arms are no longer randomized groups.** The Progression → Death comparison only includes
  patients who progressed, and it is not adjusted for later treatments.
- **Markov assumption:** the state probabilities assume that the risk of death after progression does not depend on when
  the patient progressed. This was not tested.
- **Exploratory analysis:** p-values are not corrected for multiple comparisons, and PD-L1 expression is not
  in the data.

## Changes since the course submission

[`CaseStudy_SA.qmd`](CaseStudy_SA.qmd) is the original course submission, unchanged. In the current code, which
produces the results above, three points were corrected:

- Progression-free survival now includes deaths without progression, which were censored before.
- The labels of the On study → Death and Progression → Death models were swapped.
- The arms are compared within each transition. The original fitted a separate model per arm.

The overall survival results did not change.

## Data access

**This repository contains no patient data**, only code and aggregate results. The data set was provided for the
course and is not redistributed here. Patient-level data from OAK are published as Supplementary Table 8 of
[Gandara et al. (2018)](https://www.nature.com/articles/s41591-018-0134-3), under the publisher's terms.

The code expects a data frame saved as `data/Survival.rds` (ignored by Git), with one row per patient:

| Column | Content |
|---|---|
| `ptid` | Patient identifier |
| `pfs`, `os` | Progression-free and overall survival time, in months |
| `pfscens` | 1 = progression, 0 = no progression (including deaths without progression) |
| `oscens` | 1 = death, 0 = alive at last follow-up |
| `age`, `metsites`, `ecog` | Age, number of metastatic sites, ECOG score (0 or 1) |
| `sex` | `Female`, `Male` |
| `hist` | `Non-squamous`, `Squamous` |
| `tobhx` | `Never`, `Current`, `Previous` |
| `treat` | `Docetaxel`, `Atezolizumab` |

## Running the code

```bash
# install.packages(c("survival", "mstate", "ggplot2"))
Rscript run_analysis.R data/Survival.rds   # writes results/ and figures/
Rscript run_analysis.R --synthetic         # invented patients, writes output/synthetic/
Rscript tests/test_analysis.R
```

The synthetic option runs the whole analysis without the trial data. Its results have no clinical meaning.

## References

- Rittmeyer, A., et al. (2017). Atezolizumab versus docetaxel in patients with previously treated non-small-cell lung
  cancer (OAK): a phase 3, open-label, multicentre randomised controlled trial. *The Lancet*, 389(10066), 255–265.
- Gandara, D. R., et al. (2018). Blood-based tumor mutational burden as a predictor of clinical benefit in
  non-small-cell lung cancer patients treated with atezolizumab. *Nature Medicine*, 24, 1441–1448.
- de Wreede, L. C., Fiocco, M., & Putter, H. (2011). mstate: An R package for the analysis of competing risks and
  multi-state models. *Journal of Statistical Software*, 38(7).
