# Data and assumptions

## Data

| Input | Source | File or constant |
|---|---|---|
| Gas consumption, EU27, monthly | Eurostat `nrg_cb_gasm` | `eurostat_nrg_cb_gasm_consumption_eu27_tj.csv` |
| Production, trade, stock changes | Eurostat `nrg_cb_gasm` | `eurostat_nrg_cb_gasm_balance_eu27_tj.csv` |
| Stock changes in 2022 (injection limit) | Eurostat `nrg_cb_gasm` | `eurostat_nrg_cb_gasm_stock_change_2022_tj.csv` |
| Imports by partner, monthly | Eurostat `nrg_ti_gasm` | `eurostat_nrg_ti_gasm_eu27_tj.csv` |
| Imports by partner, annual | Eurostat `nrg_ti_gas` | `eurostat_nrg_ti_gas_annual_eu27_tj.csv` |
| Heating degree days since 1985 | Eurostat `nrg_chdd_m` | `eurostat_nrg_chdd_m_eu27.csv` |
| Storage level and capacity | Gas Infrastructure Europe, AGSI | constants in `gas_model.py` |
| Gas price, annual means for 2027 and 2028 | European Central Bank, December 2026 projections | constants in `gas_model.py` |
| European gas price, 2021 and 2022 | International Monetary Fund | text of the paper only |

The Eurostat values were transcribed from the Eurostat interface on 27 December 2026. Monthly degree days add up to the published annual totals, and the gas balance closes to within 0.4% of consumption. The monthly import-by-country file has no such total to check against, so compare it with a fresh download before relying on it. Eurostat revises these series.

Known gaps: no Russian figure for March 2024, and no Russian pipeline figure for October 2025. The second is filled with the mean of its neighbours.

## Assumptions (judgement, not data)

| Assumption | Value | Tested |
|---|---|---|
| Share of Russian LNG lost in winter | 0.5 | 0 and 1 |
| Share lost in summer | 0.1 | 1 |
| LNG states, first quarter | 0.90, 1.05 and 1.20 times Q1 2026, equal weights | shown separately in Table 2 |
| Price response of demand | 5% lower use | 0% and 10% |
| LNG supply elasticity | 0.5 | 0.2 and 1.0 |
| Saving elasticity | 0.10 | 0.05 and 0.20 |
| Cost of a shortage | EUR 500/MWh | EUR 1,000/MWh |
| Error in other supply | 20 TWh a quarter | no |
| Quarterly price path | straight line through the two annual means | 2028 value of EUR 55 |
