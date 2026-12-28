# CLAUDE.md

Guidance for working in this repository. The user writes German; the paper, README and supplement are in English.

## What this is

Code, data pipeline and paper for *Drain-Based Irrigation Scheduling with Offline Reinforcement Learning in
Protected Strawberry Cultivation* (N. Böhringer, P. Graf, N. C. Stache, Heilbronn University).
Journal: agricultural engineering.eu, manuscript ID **AE2613**. `README.md` describes the notebooks in detail.

## Where things are

| Path | Content |
| --- | --- |
| `data/CSV AgrarMeteo/csv` | Raw weather station data (14 stations) |
| `data/script/getFormula.ipynb` | Calibration of the ET/drainage model (Figure 2, Figure 5, Table 1) |
| `data/script/formulaEvo.py`, `creatEpis.ipynb` | Model and script that generated the training episodes |
| `data/episFormula/` | Episode datasets, one CSV per episode (git-ignored) |
| `script/` | Training and evaluation notebooks |
| `script/logs/` | Models and metrics (git-ignored) |
| `docs/Paper/` | Manuscript, supplement, journal template |
| `docs/Review/` | Responses to the reviewers, figure script |
| `docs/Quellen/` | Cited papers as PDF |

### Paper to data

| Paper | Source |
| --- | --- |
| Interval-based training data | `data/episFormula/8 single epi simulated` (35,805 episodes, 859,177 steps, of which 431,229 up to the irrigation) |
| Full-day-based training data | `data/episFormula/7.3 correct drain` (11,424 episodes, 1,028,955 steps) |
| Table 2 / Figure 7a, interval | `script/testModelsMultiEpisode.ipynb`, models in `script/logs/8 single epi simulated_top3_algos_final/d3rlpy_logs_500k` |
| Table 2 / Figure 7b, full-day | `script/testModelsDayEpisodeEvaluation.ipynb`, models in `script/logs/7.3 correct drain_100pct_final/d3rlpy_logs` |

Environment: `.venv`, Python 3.10.11, d3rlpy 2.8.1, PyTorch 2.5.1+cu121.

## Review status (Revision 1, 2026-12-28)

Both reviewers recommend minor revision. Reviews: `docs/AE2613_Boehringer_Bewertungsprotokoll_Rev1.pdf` and
`_Rev2.pdf` (form fields without extractable text, render them to read them). The editor asks for one structured
response per reviewer that shows how and where each comment was addressed.

- `docs/Paper/Drain-Based Irrigation Scheduling.docx`: submitted version, identical to
  `docs/Eingereichtes Paper ….docx`. **Do not change it.**
- `docs/Paper/… (Revision 1).docx`: clean revised version.
- `docs/Paper/… (Revision 1, Tracked Changes).docx`: same content with tracked changes.
- `docs/Paper/Supplement (Revision 1).docx`: S1 calibration, S2 data, S3 algorithms, S4 evaluation. Contains two
  yellow author notes that must be resolved and deleted before submission.
- `docs/Review/Stellungnahme Reviewer 1.docx` (German), `Stellungnahme Reviewer 2.docx` (English).

Figure numbers changed: new Figure 3; old 3, 4, 5, 6 are now 4, 5, 6, 7. Eq. 10 is new.

## Open discrepancies between paper and code

Found during the revision. The authors have to decide on them; do not fix or paper over them silently.

1. **Training data model.** `formulaEvo.py` generated both datasets, but it uses its own weekly Kc curve (0.5 to 2.6),
   an area factor of 4 and a Kr·√ΔT term, not the calibrated Kc of Figure 2 / Table 1.
2. **Sign in Eq. 6.** Paper: ET ≥ drip − drain_target. `creatEpis.ipynb`: `irrigation_amount + drain_offset`.
3. **PLAS never left the warm-up.** The PLAS models in Table 2 ran 500,000 steps with `warmup_steps=500000`. Actor and
   critics are identical in the first and last checkpoint; only the VAE was trained. Runs with an updated actor:
   `8 single epi simulated_top3_algos_final/d3rlpy_logs_1M/PLAS_20260213151224` and
   `7.3 correct drain_100pct_final/models/PLAS_20260215154500` (warm-up 100,000).
4. **Table 2, full-day, meas: rows are swapped.** According to the notebook 89.91 % belongs to IQL, 98.90 % to PLAS and
   99.12 % to BCQ. The paper lists them as BCQ, IQL, PLAS. Figure 7b is correct.
5. **Episode counts in Table 2.** Paper: 481 / 107 measured episodes. Evaluated folders: 440 / 56.
6. **R² in Table 1.** 0.69 is the squared correlation; 1 − SSres/SStot is 0.62.

## Working rules

- Changes to the manuscript stay minimal and tied to a reviewer comment. Keep the clean and the tracked version in sync,
  and update the responses when a figure, equation or section moves.
- Regenerate figures with `docs/Review/figures/make_figures.py`. It reads `daily_evaporation.csv`; `--refresh`
  queries InfluxDB again (read-only).
- `getFormula.ipynb` and `preprocessInfluxDB.ipynb` contain a hard-coded InfluxDB token. Never print it, copy it or put it in new files.
- The dataset folders hold tens of thousands of small files. Read them in parallel or sample them.
- Do not commit or push unless asked.
