# E05_gasto-doenca-falciforme-sus

Code for: Public hospital expenditure on sickle cell disease in Brazil, 2015–2025 - trends, drivers, geographic distribution and concentration among patients (SIH/SUS, R).

Archived in Zenodo: https://doi.org/10.5281/zenodo.24993563

## Data

The admission extracts are not distributed here. Build them from the public DATASUS files with `2.code/00_extracao_microdatasus.R` (internet access and about 60 GB of free disk space). It writes `sih_d57_2015_2026.parquet` and `sih_hospitais_ano.parquet` to `1.data/raw/`.

Auxiliary public tables included in the repository:

| Folder | Content | Source |
|---|---|---|
| `1.data/raw/territorial/` | municipalities, health regions and macro-regions | DATASUS territorial database (health regions checked against the June 2026 version) |
| `1.data/raw/territorial/municipios_coord.csv` | coordinates of municipal seats | `tabMun` table of the `microdatasus` package |
| `1.data/raw/externo/` | state population, 2015–2025 | IBGE, SIDRA table 6579 |

## How to run

Run every command from the root of the repository.

1. Copy the monthly IPCA series. **Without this step the scripts deflate by annual rates and the values differ from those in the article.**

   ```bash
   cp 2.code/verificacao/ipca_mensal.csv 1.data/raw/
   ```

2. Run the main pipeline (scripts 01 to 05):

   ```bash
   Rscript 2.code/run_all.R
   ```

3. Run the sensitivity analyses and diagnostics, which are not part of `run_all.R`:

   ```bash
   Rscript 2.code/06_sensibilidades_bootstrap.R
   Rscript 2.code/07_diagnosticos_modelo.R
   Rscript 2.code/08_pendencias_robustez.R
   Rscript 2.code/09_sensibilidades_modelo_C.R
   Rscript 2.code/10_uti_e_tendencia_sem_transplante.R
   ```

The scripts in `2.code/verificacao/` recompute results reported in the article, including the monthly trend models (see `LEIA-ME.txt` there). Set the environment variable `E05_ROOT` to run from another folder.

## Requirements

R (analyses run with R 4.6.2) and the packages `arrow`, `broom.mixed`, `DHARMa`, `dplyr`, `forcats`, `ggplot2`, `glmmTMB`, `lme4`, `lmtest`, `marginaleffects`, `MASS`, `mice`, `microdatasus`, `nlme`, `performance`, `quantreg`, `readr`, `sandwich`, `splines`, `stringr` and `tidyr`.

## Licence

MIT (see `LICENSE`).
