# Periodic hill, Reichardt, Alex (A100)

The Reichardt run on Alex of the report (Section "Periodic hill"), uploaded
again on 2 Dec 2026 and evaluated with the current scripts. Neko's
`reichardt` wall model (kappa 0.41, C 7.8, B1 11, B2 3), N = 8, 3344
elements. One NVIDIA A100, CUDA, Neko 1.99.9 (build of 23 Oct 2026).

The job restarted from a checkpoint at t = 100.1 (before the statistics
start), so the statistics are one series from t = 150 to 600, windows of 50
time units. The case writes no wall statistics.

Files:
- `summary.txt`: output of the scripts (below).
- `wall_alex.csv`: along the hill wall, x, y, <u_t>, h, C_f (Reichardt law
  on the mean flow).
- `profiles_alex.csv`: profiles at x/h = 0.5, 1, 2, 3, 4, 6.

Commands (run directory `alex` with all stats files of the run):

```bash
A=../analysis
python3 -I $A/wall_summary.py alex 150 --model reichardt --out wall_alex.csv
python3 -I $A/ph_stats.py     alex 150 --x 0.5,1,2,3,4,6 --out profiles_alex.csv
```

Results (same as in the report): separation x/h 0.55, reattachment 2.71
(per window 2.71 +- 0.03), C_f on the mean flow -0.0006 in the bubble,
0.0119 on the windward face.

Timing (from the log): median 0.051 s per step, Delta t 3.36e-3 (median),
mean CFL 0.49; 149 571 steps from t = 100.1 to 600 in 2.18 h, about 16 s per
time unit.

Forces (`../forces_from_log.py` on the log, then `ph_forces.py --from-time
150`, see `summary.txt`): hill pressure drag Fx_p 0.0447 +- 0.0005, hill friction Fx_v 0.00212, top-wall friction 0.00605, forcing 0.00929, balance 1.008.
