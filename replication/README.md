# Replication package: Winter without Yamal

Author: Pranav Varshan Mohanraj Jothimani (ORCID 0009-0009-7650-7493)

## Run

    pip install numpy pandas scipy statsmodels matplotlib
    python gas_model.py       # about three minutes on two cores, writes results/
    python make_figures.py    # writes ../figures/

Seeds are fixed, so the results files reproduce exactly on the same library versions
(Python 3.13, numpy 2.5, pandas 3.0, scipy 1.18, statsmodels 0.15) and to rounding on others.

## Files

| File | Content |
|---|---|
| `gas_model.py` | Demand regression, Monte Carlo of the 31 March 2027 stock, stochastic programme |
| `make_figures.py` | Figures 1 to 3 |
| `data/eurostat_nrg_cb_gasm_consumption_eu27_tj.csv` | EU27 inland gas consumption, monthly, TJ (GCV), 2015-01 to 2026-10 |
| `data/eurostat_nrg_cb_gasm_balance_eu27_tj.csv` | Other lines of the EU27 gas balance, 2023-01 to 2026-10 |
| `data/eurostat_nrg_ti_gasm_eu27_tj.csv` | Imports from Russia, and LNG by main origin, 2021-01 to 2026-10 |
| `data/eurostat_nrg_ti_gas_annual_eu27_tj.csv` | The same by year, 2021 to 2024; the 2024 value sets the volume of Russian LNG |
| `data/eurostat_nrg_cb_gasm_stock_change_2022_tj.csv` | EU27 stock change, 2022-03 to 2022-10; sets the injection limit |
| `data/eurostat_nrg_chdd_m_eu27.csv` | EU27 heating degree days, monthly, 1985 to 2025 |
| `results/` | Output behind Tables 2 to 4 and Table A1 |

## Data notes

* Eurostat series were read on 27 December 2026 (dataset update of 21-22 December 2026).
  Monthly degree days sum to Eurostat's annual totals. The gas balance closes to within 0.4% of consumption.
* Empty cells are values that Eurostat does not report. October 2025 shows no Russian pipeline gas,
  which the code treats as a reporting gap and fills with the mean of September and November 2025.
* `lng_not_specified` starts in July 2025 because earlier months were not collected.
* Inputs that are not from Eurostat (storage levels from Gas Infrastructure Europe, price assumptions from the
  European Central Bank) are constants at the top of `gas_model.py`. Assumptions of my own are in `PAR` and
  `Inputs.mult`. Full references are in the paper.
* Source acknowledgements: Eurostat; Gas Infrastructure Europe (AGSI); European Central Bank.
