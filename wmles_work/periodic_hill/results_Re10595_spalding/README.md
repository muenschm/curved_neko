# Periodic hill, Spalding, Alex (A100)

Production run with Neko's `spalding` wall model (kappa 0.41, B 5.2), case
file `../spalding/periodic_hill_spalding.case` (identical to the case file
of the run, `periodic_hill_spalard.case`). N = 8, 3344 elements, statistics
from t = 150, windows of 50 time units, end t = 600; `wall_stats2d` holds
<|tau_w|> (user_stats of `tau`).

- Alex: one NVIDIA A100, CUDA, one job (Neko 1.99.9, build of 23 Oct 2026).
  Uploaded on 2 Dec 2026.

Files:
- `summary.txt`: output of the scripts (below).
- `wall_alex.csv`: along the hill wall, x, y, <u_t>, h, C_f (Spalding law
  on the mean flow), C_f (from <|tau_w|>, signed with <u_t>).
- `profiles_alex.csv`: profiles at x/h = 0.5, 1, 2, 3, 4, 6.

Commands (run directory `alex` with all stats files of the run):

```bash
A=../analysis
python3 -I $A/wall_summary.py alex 150 --model spalding --out wall_alex.csv
python3 -I $A/ph_stats.py     alex 150 --x 0.5,1,2,3,4,6 --out profiles_alex.csv
# figures (Gloerfelt & Cinnella database in GLOERFELT_DIR)
python3 -I $A/ph_plots.py --ref GLOERFELT_DIR \
    --run "Spalding, A100" alex 150 spalding \
    --outdir figs --tag spalding --title "Spalding, Alex (A100)"
```

The last statistics file (`*.f00009`, t = 600.003) is a window of one time
step without samples; the scripts skip it ("empty").

## Results

Alex runs; Reichardt and Duprat (new version, bcb0e5a) from the report and
`../results_Re10595_duprat_v2`.

| | Spalding | Reichardt | Duprat (new) | reference |
|---|---|---|---|---|
| separation x/h | 0.52 | 0.55 | 0.44 | -0.12 (LES) |
| reattachment x/h, mean field | 2.84 | 2.71 | 3.64 | 4.31 (LES), 4.21 (exp.) |
| reattachment per window | 2.86 +- 0.06 | | 3.64 +- 0.04 | |
| C_f min in the bubble (model on mean flow) | -0.0007 | about -0.0007 | -0.0045 | -0.0044 |
| C_f max windward (model on mean flow) | 0.0125 | 0.011-0.012 | 0.036-0.038 | 0.033 |

Spalding behaves like Reichardt, as expected for two equilibrium laws:
early reattachment and a weak bubble.

Timing (from the log, `Total time for step`, `CFL ... dt`):

- median 0.056 s per step, Delta t 3.30e-3 (median), mean CFL 0.48;
- 181 956 steps, 2.88 h for 600 time units, about 17 s per time unit.

Forces (`../forces_from_log.py` on the log, then `ph_forces.py --from-time
150`, see `summary.txt`): hill pressure drag Fx_p 0.0484 +- 0.0011, hill friction Fx_v 0.00218, top-wall friction 0.00681, forcing 0.01008, balance 1.009.
