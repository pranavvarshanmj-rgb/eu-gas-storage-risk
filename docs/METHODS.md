# Method notes

Everything is in `replication/gas_model.py`. Energy is in TWh, gross calorific value.

## 1. Demand model (`Inputs.design`, `Inputs.__init__`)

Daily gas use in a month depends on heating degree days per day, the calendar month, and whether the month falls after September 2022. The slope on degree days may also change after the crisis.

- Sample: January 2015 to December 2025 without July 2021 to December 2022, 114 months.
- Least squares, with standard errors robust to autocorrelation (three lags).
- R² is 0.976. One degree day now adds 0.60 TWh (standard error 0.08).

*Why leave out the crisis months?* Prices and policy were changing too fast for a stable link between weather and demand.

## 2. Out-of-sample test (`leave_one_year_out`)

2023, 2024 and 2025 are left out in turn and predicted from their weather. The average quarterly error is 4.3%. The winter-quarter error (root mean square, 65 TWh) is carried into every simulation, so the results include the model's own uncertainty.

## 3. Weather sample

Each quarter's degree days since 1985 are measured as distances from their linear trend, and the trend is read at 2027. Without this step, winters from the 1980s would make 2027 look too cold. Table 4 shows the results without it.

## 4. Storage on 31 March 2027 (`end_march`)

Closing stock = opening stock + other supply + Russian pipeline gas + LNG − lost Russian LNG − demand + error.

200,000 draws combine a past winter, one of three LNG states with equal weight, and two error terms. The three cases (no ban, half recovered, none recovered) use the same draws, so the differences between them come from the ban alone.

## 5. The refill (`solve`)

A two-stage stochastic linear programme.

- **Stage 1 (April to September 2027):** buy LNG and pay for savings before the winter is known.
- **Stage 2 (October 2027 to March 2028):** the winter is revealed and purchases, savings and withdrawals adjust.
- LNG gets dearer as more is bought. The curve is cut into linear steps so the problem stays linear.
- Gas left in March 2028 is worth what it would cost to replace that summer.
- 123 April states with 30 winters each, solved with HiGHS through SciPy.

`calibrate` scales the supply curve (factor 1.33) so the average model price matches the European Central Bank price path. The path already reflects the ban, so the legislated case is the baseline.

## 6. Policy runs and tests

- `one_replication` solves the ban timetables, the filling targets from 75% to 90%, and a plan made for the average winter only.
- That last run gives the value of the stochastic solution: about EUR 6 million, close to zero. Uncertainty shows up in the risk of a low stock and hardly at all in expected cost.
- `one_sensitivity` changes one assumption at a time and recalibrates.

## Questions worth being able to answer

1. Why is one EU-wide tank acceptable here, and which countries does it hide?
2. Why use 0.5 for the LNG supply elasticity, and what changes at 0.2 and 1.0?
3. Why does the cheapest plan leave storage so low? (Look at the falling price path.)
4. Why is the value of the stochastic solution near zero while the risk is large?
5. Why take Russian LNG from Eurostat's annual file and not the monthly one?
6. What would daily time steps change?
