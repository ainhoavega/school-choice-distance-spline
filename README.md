# Distance and school choice: a semiparametric model of choice among schools

R code for the article *Distance and School Choice: A Semiparametric Model of Choice among Schools in a Bilingual Education System*.

## Data

The analysis uses confidential administrative records of the Department of Education of the Basque Government (2 ESO assessment censuses of 2015 and 2017, enrollment and admission registers). The data were provided under a data use agreement that restricts their use to research purposes, so they are not included here. Requests for access should be addressed to the Department of Education of the Basque Government.

The scripts start from a cleaned student-level file (`mnl_clean_variables_v2.rds`) built from those registers. Its location can be set with the environment variables documented at the top of each `01_build.R`.

## Structure

| Folder | Content |
|---|---|
| `Scripts/v14_school_level/R` | Main specification: conditional logit over the schools within 30 km of the home, one constant per school, distance decay as a natural spline in log(1 + km) |
| `Scripts/v14_postal_centroid/R` | Same pipeline with every home located at the centroid of its postal code (robustness, Appendix Table A1) |
| `Scripts/check_first_choice` | Share of applicants admitted to their first-choice school |

## Run order (from `Scripts/v14_school_level`)

1. `Rscript R/00_validate_estimator.R`: checks the estimator against `survival::clogit` on simulated data.
2. `Rscript R/01_build.R`: estimation sample and choice sets.
3. `Rscript R/02_parametric.R`: models with distance in kilometers and in log(1 + km).
4. `Rscript R/03_spline.R`: natural spline, number of basis functions chosen by 5-fold cross-validation (Table 5, Figure 1 data).
5. `Rscript R/04_figure.R`: Figure 1.
6. `Rscript R/05_ses_distance.R`: interactions of the socio-economic index with distance (Table 6).
7. `V14_RADIUS=20 V14_TAG=_r20 Rscript R/01_build.R`, `V14_RADIUS=50 V14_TAG=_r50 Rscript R/01_build.R`, then `Rscript R/06_robustness.R` (Appendix Table A1).
8. `Rscript R/07_descriptives.R`: Tables 1, 3 and 4.
9. `Rscript R/09_figure_ses.R`: Figure 2 and Table 7.
10. `Rscript R/10_inference_shares.R`: Appendix Tables A2 and A3.
11. `Rscript R/11_radius_fixed_sample.R`: Appendix Table A1, choice sets of 20, 30 and 50 km on the same students.

The postal-code version runs in the same order from `Scripts/v14_postal_centroid`, after `R/00_postal_home.R`.

R 4.x; packages are listed in the `sessionInfo` files written by scripts 03 and 10.
