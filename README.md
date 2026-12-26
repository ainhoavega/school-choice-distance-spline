# Distance and school choice: a semiparametric model of choice among schools

R code for the article *Distance and School Choice: A Semiparametric Model of Choice among Schools in a Bilingual Education System*.

## Data

The analysis uses confidential administrative records of the Department of Education of the Basque Government (2 ESO assessment censuses of 2015 and 2017, enrollment and admission registers). The data were provided under a data use agreement that restricts their use to research purposes, so they are not included here. Requests for access should be addressed to the Department of Education of the Basque Government.

## Input dataset

The code starts from one student-level file, `data/school_choice_distances.rds`, in which the distances between homes and schools are already calculated. The file is not in this repository: it is confidential like the registers it comes from, since the distances from a home to several known schools are enough to locate it. Its path can be changed with the environment variable `V14_DATA`.

**How the distances were calculated.** Home and school addresses were geocoded with ArcGIS. The distance is the great-circle (haversine) distance in kilometers from the home to each school that teaches 2 ESO in the wave. There are two versions:

- *address*: the home is at its full address when the register of admissions records it, and at the centroid of its postal code otherwise (main specification);
- *postal*: every home is at the centroid of its postal code (robustness, Appendix Table A1).

The file is an R list with three elements. `distance_address` and `distance_postal` each hold one matrix per wave (`"2015"`, `"2017"`), with a row per student (row names: `studentID`), a column per school (column names: `schoolID`) and the distance in kilometers in each cell; rows are `NA` when the home could not be located. `students` is a data frame with one row per 2 ESO student:

| Variable | Content |
|---|---|
| `studentID` | Pseudonymized student identifier, unique across waves |
| `academic_year_end` | Wave: 2015 or 2017 |
| `territory` | Province: 1 or `ARA` Álava, 2 or `BIZ` Bizkaia, 3 or `GIP` Gipuzkoa |
| `schoolID` | School attended |
| `school_located` | `TRUE` if the school attended has a geocoded address |
| `school_choice_6` | Network (`Pu` public, `Pr` private) and language model (`A`, `B`, `D`) attended, e.g. `PuD` |
| `langhome_basque` | 1 if Basque is spoken at home |
| `isec_student` | Socio-economic index of the student |
| `home_address_source` | `admision_home_address` (full address available) or `matricula_postal_code` (postal code only) |
| `home_status_address`, `home_status_postal` | Home location in each version: `located`, `missing`, or `default_point` (the geocoder found no match and returned a default point; these records are excluded) |
| `postal_area_address`, `postal_area_postal` | Postal-code area of the home in each version, as an arbitrary number; used to cluster standard errors. In the address version, a home at its full address is assigned to the nearest postal-code centroid |
| `applied_1eso` | `TRUE` if the student applied for a place in 1 ESO |
| `option_1`, `option_2`, `option_3`, `assigned_school` | Schools listed in the application, in order, and school assigned |

## Structure

| Folder | Content |
|---|---|
| `Scripts/v14_school_level/R` | Main specification: conditional logit over the schools within 30 km of the home, one constant per school, distance decay as a natural spline in log(1 + km) |
| `Scripts/v14_postal_centroid/R` | Same pipeline with every home located at the centroid of its postal code (robustness, Appendix Table A1) |
| `Scripts/check_first_choice` | Share of applicants admitted to their first-choice school |

## Run order (from `Scripts/v14_school_level`)

1. `Rscript R/00_validate_estimator.R`: checks the estimator against `survival::clogit` on simulated data.
2. `Rscript R/01_build.R`: estimation sample and choice sets, from the input dataset.
3. `Rscript R/02_parametric.R`: models with distance in kilometers and in log(1 + km).
4. `Rscript R/03_spline.R`: natural spline, number of basis functions chosen by 5-fold cross-validation (Table 5, Figure 1 data).
5. `Rscript R/04_figure.R`: Figure 1.
6. `Rscript R/05_ses_distance.R`: interactions of the socio-economic index with distance (Table 6).
7. `V14_RADIUS=20 V14_TAG=_r20 Rscript R/01_build.R`, `V14_RADIUS=50 V14_TAG=_r50 Rscript R/01_build.R`, then `Rscript R/06_robustness.R` (Appendix Table A1).
8. `Rscript R/07_descriptives.R`: Tables 1, 3 and 4.
9. `Rscript R/09_figure_ses.R`: Figure 2 and Table 7.
10. `Rscript R/10_inference_shares.R`: Appendix Tables A2 and A3.
11. `Rscript R/11_radius_fixed_sample.R`: Appendix Table A1, choice sets of 20, 30 and 50 km on the same students.

The postal-code version runs in the same order from `Scripts/v14_postal_centroid`, starting at step 2. `R/04b_figure_B10.R` redraws its Figure 1 with 10 basis functions.

`Scripts/check_first_choice/first_choice.R` runs after step 2.

Step 1 is the only one that runs without the confidential dataset.

R 4.x; packages are listed in the `sessionInfo` files written by scripts 03 and 10.
