# Winter without Yamal

Storage risk and refill costs as the European Union bans Russian gas.

Pranav Varshan Mohanraj Jothimani · ORCID [0009-0009-7650-7493](https://orcid.org/0009-0009-7650-7493) · working paper, December 2026

**[Read the paper (PDF, 8 pages)](winter_without_yamal.pdf)**

## The question

The EU stops importing Russian LNG under long-term contracts on 1 January 2027. The last pipeline contracts end by 1 November 2027. The project asks:

1. How far does the LNG ban change the chance of a very low gas stock on 31 March 2027?
2. How full should storage be on 1 October 2027, and what does the legal filling target cost?

## Main results

| Result | Value |
|---|---|
| Median EU storage on 31 March 2027 | 26% full (5th to 95th percentile: 9% to 41%) |
| Chance of ending below 20%, no ban | 20% |
| Chance of ending below 20%, ban with half of the cargoes recovered | 28% |
| Chance of ending below 20%, ban with none recovered | 37% |
| Cheapest fill on 1 October 2027 | 66% on average (legal target: 90%) |
| Extra cost of a 75% floor | about EUR 2.4 billion |
| Chance of March 2028 below 15%, without and with that floor | 52% and 27% |

![Distribution of EU storage on 31 March 2027](figures/fig2_end_of_winter.png)

![Cost-minimising refill and the cost of a filling target](figures/fig3_refill.png)

## Method in brief

- **Demand:** regression of EU27 gas use on heating degree days, 2015 to 2025, tested by leaving out one year at a time.
- **This winter:** 200,000 simulated winters drawn from 41 years of weather, three LNG states and the model's own forecast error.
- **Next winter:** a two-stage stochastic linear programme of about 193,000 variables, solved ten times with fresh draws.

[docs/METHODS.md](docs/METHODS.md) explains each step and where it sits in the code. [docs/DATA_AND_ASSUMPTIONS.md](docs/DATA_AND_ASSUMPTIONS.md) lists every input and separates data from judgement.

## Run it

```bash
pip install -r requirements.txt
cd replication
python gas_model.py       # about three minutes on two cores, writes results/
python make_figures.py    # writes ../figures/
```

To rebuild the paper, run `pdflatex winter_without_yamal.tex` twice in the main folder.

## What is where

| Path | Content |
|---|---|
| `winter_without_yamal.tex`, `.pdf` | The paper |
| `figures/` | Figures 1 to 3 as PDF (for the paper) and PNG |
| `replication/gas_model.py` | Demand model, simulation and stochastic programme |
| `replication/make_figures.py` | Draws the figures |
| `replication/data/` | Eurostat input series (CSV) |
| `replication/results/` | Output behind every table |
| `docs/` | Method notes, data sources and assumptions |

## Limits

The EU is one storage tank with no internal bottlenecks, and time runs in quarters. The LNG states, their equal weights and the share of cargoes recovered are assumptions. The price effect depends heavily on how fast LNG supply responds. The paper has not been peer reviewed.

Data: Eurostat; Gas Infrastructure Europe (AGSI); European Central Bank; International Monetary Fund.

AI assistance (Claude) was used for the literature search, data collection, code and drafting.
