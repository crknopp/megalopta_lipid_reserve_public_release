# Data and code for: Group living predicts lipid reserves in tropical, facultatively eusocial sweat bees

Charlotte R. Knopp, Maya O. Cabrera, Wee-Ern Lau, Sally A. Menaker, William T. Wcislo,
Andrea L. Graham, and Sarah D. Kocher

Contact: Charlotte R. Knopp, charlotte.knopp@princeton.edu

Preprint: <https://doi.org/10.64898/2026.12.20.773337>

Data and R code for the analyses of abdominal lipid in *Megalopta genalis* and *M. amoena*
collected from nests in Panamá (2024–2026). The scripts reproduce Figures 2–6, Online Resources
1 and 2, and the model checks reported in the Methods.

## Running the code

Required R packages: dplyr, ggplot2, patchwork, lme4, lmerTest, pbkrtest, emmeans, and MASS. The
Online Resource 1 table also needs officer and flextable.

`scripts/00_setup.R` defines the analysis sample and is loaded by every other script. Run scripts
from the main folder, e.g., `Rscript scripts/fig2_body_size.R`. Figures are saved to `figures/` and
the Online Resource 1 table to `tables/`.

## Data

`data_tables/bees.csv` has one row per bee, and `data_tables/nests.csv` has one row per nest. Bees
whose samples were lost or compromised, or whose caste could not be assigned, were excluded
beforehand and are not included in the table. Blank cells are missing values; dates are DD-MM-YY.

| Column (`bees.csv`) | Description |
|---|---|
| `bee_id`, `nest_id` | Bee and nest IDs; `nest_id` matches `nests.csv` |
| `collection_date`, `collection_period`, `season` | Date collected; collection period (`FA24`, `WIN25`, `FA25`, or `WIN26`); season (`Wet` for FA, `Dry` for WIN) |
| `species` | `M. genalis` or `M. amoena` |
| `caste` | `Queen`, `Worker`, or `Solitary Reproductive` |
| `wing_wear` | Number of nicks in the forewing margins |
| `itd_mm` | Intertegular distance (mm) |
| `ovary_width_mm` | Ovary width (mm) |
| `lipid_g` | Abdominal lipid mass (g) |
| `n_females_in_nest` | Number of females in the nest |

| Column (`nests.csv`) | Description |
|---|---|
| `nest_id`, `collection_date`, `collection_period`, `season`, `species` | As in `bees.csv` |
| `n_pollen`, `n_egg`, `n_larva`, `n_pupa`, `n_callow`, `n_empty` | Cells by contents |
| `n_no_rattle` | Closed cells that do not rattle (egg or larva) |
| `n_unrecorded` | Cells with no stage recorded |
| `n_total_cell_count` | Total number of brood cells |
| `n_developing_brood` | Eggs + larvae + pupae + no-rattle cells + callows in closed cells |

## Software

R 4.5.2; versions of the main packages are in the Methods of the paper.

## License

CC BY 4.0 (see `LICENSE`).
