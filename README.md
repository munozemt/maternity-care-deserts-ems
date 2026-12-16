# Maternity Care Deserts and the Ambulance Journey of Pregnant Patients in the United States

Stata code for the analyses reported in the article of the same title (Muñoz-Carrillo JM, Crowe RP, Contreras-Loya D).

## Data

The study uses the 2023 and 2024 ESO Data Collaborative research data sets, which are not included in this repository. The authors are not permitted to share these data. They are available only to reviewers who request them from ESO. The code expects these files in `Data/`, where `YYYY` is 2023 or 2024:

- `YYYY_ESO_Patient.dta`, `YYYY_ESO_Narrative.dta`, `YYYY_ESO_Narrative_SecondaryImpressions.dta`, `YYYY_ESO_Incident_v3.dta`, `YYYY_ESO_FC_Other_v2.dta`
- `YYYY_ESO_MCDR2026.csv` (March of Dimes maternity care access of the county of the incident)
- `2023_ESO_Urbanicity_GeographicRegion.dta` and `2024_ESO_Urbanicity_GeographicRegion.csv` (rurality and census region of the scene)
- `2023_ESO_SVI_Scene.dta` and `2024_ESO_SVI.dta` (Social Vulnerability Index of the scene census tract)

## Files

| File | Content |
|---|---|
| `1_sample.do` | Builds the analytic file of pregnant and comparison transports and the sample flow (`work/pool.dta`, `work/analytic.dta`, `work/flow.dta`, `work/excluded.dta`). |
| `2_analysis.do` | Poisson pseudo-maximum likelihood models of transport distance and time with agency × rurality × year strata, adjusted mean additional distance and time, rurality-standardized access contrasts, linear models, wild cluster bootstrap by agency, delivery outcomes, and response times. |
| `3_robustness.do` | Sensitivity analyses, agencies serving more than one access category, additional transport hours, documented reason for the choice of destination, inference by census division, delivery checks, and additional deliveries in absolute numbers (`results/robust/`). |
| `4_tables.do` | Tables, figure, and supplementary eTables, written to one Word document (`results/Tables.docx`). |
| `run_all.do` | Runs the four do-files in sequence. |

## How to run

1. Set the project folder in the `global` line at the top of each do-file and of `run_all.do`.
2. Run `run_all.do`, or run `1_sample.do`, `2_analysis.do`, `3_robustness.do`, and `4_tables.do` in that order.

## Software

Stata 16 or later (the analyses were run in StataNow 19.5 SE). The analyses require `ftools`, `reghdfe`, `ppmlhdfe`, and `boottest` from SSC:

```
ssc install ftools
ssc install reghdfe
ssc install ppmlhdfe
ssc install boottest
```
