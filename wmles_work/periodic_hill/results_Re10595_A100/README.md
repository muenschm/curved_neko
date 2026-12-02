# Periodic hill, Re_h = 10595: Duprat, Reichardt and Spalding on one A100

Figures and summary of the three wall models on Alex (one NVIDIA A100,
CUDA), same case otherwise: N = 8, 3344 elements, statistics t = 150 ... 600
in windows of 50 time units. Reference: LES database of Gloerfelt &
Cinnella (FTC 103, 2019), 512x256x256 for the profiles, four grids for C_f.

| run | wall model | evaluation |
|---|---|---|
| Duprat | `duprat`, version bcb0e5a (paper version, as in #2888) | `../results_Re10595_duprat_v2` |
| Reichardt | `reichardt`, kappa 0.41, C 7.8, B1 11, B2 3 | `../results_Re10595_reichardt` |
| Spalding | `spalding`, kappa 0.41, B 5.2 | `../results_Re10595_spalding` |

Figures (`*_A100.png`):
- `profiles_u`, `profiles_v`, `profiles_upup`, `profiles_vpvp`,
  `profiles_upvp`: profiles at x/h = 0.05, 0.5, 1, 2, ..., 8, the runs
  down to the wall. Note: with the wall-stress condition the wall-parallel
  velocity at the wall is not zero; the near-wall backflow at x/h = 0.5
  and 1 (about -0.16 at the wall at x/h = 1 with Reichardt and Spalding)
  shifts the curves, drawn at x/h + 0.8 u, upstream, where they overlap the
  hill. `--from-sampling` draws the runs only above the wall-model
  sampling points instead (decided on 2 Dec 2026 to keep the full profiles
  for now);
- `cf_bottom`: C_f along the hill wall, reconstructed from the mean
  wall-parallel velocity at the sampling point with the wall law of each run
  (Duprat with its <dp/ds>), against the 512x256x256 grid of the reference
  as for the profiles (`--cf-grids finest`, no experimental reattachment
  point: `--no-exp`);
- `hplus_bottom`: sampling height of the wall model in wall units,
  h+ = h u_tau / nu, along the hill wall; u_tau of each run from its C_f in
  `cf_bottom` (wall law on the mean flow), and for comparison h+ with u_tau
  of the reference (512x256x256). h (wall-normal distance of GLL row 3) is
  the same in all runs, 0.062h ... 0.109h;
- `wall_alpha_dpds`: <alpha> and <dp/ds> of the Duprat run.

Command (run directories `duprat`, `reichardt`, `spalding` with all stats
files of each run, the Gloerfelt & Cinnella files in GLOERFELT_DIR):

```bash
A=../analysis
python3 -I $A/ph_plots.py --ref GLOERFELT_DIR \
    --run "Duprat"    duprat    150 duprat \
    --run "Reichardt" reichardt 150 reichardt \
    --run "Spalding"  spalding  150 spalding \
    --outdir . --tag A100 --no-tau --cf-grids finest --no-exp \
    --title "Periodic hill, Re_h = 10595, wall-modelled LES (Neko, one A100)"
```

## Summary

C_f from the wall law on the mean flow (`wall_summary.py`); reference values
of the LES and the experiment as in the report.

| | Duprat | Reichardt | Spalding | reference |
|---|---|---|---|---|
| separation x/h | 0.44 | 0.55 | 0.52 | -0.12 (LES) |
| reattachment x/h, mean field | 3.64 | 2.71 | 2.84 | 4.31 (LES), 4.21 (exp.) |
| reattachment per window | 3.64 +- 0.04 | 2.71 +- 0.03 | 2.86 +- 0.06 | |
| C_f min in the bubble | -0.0045 | -0.0006 | -0.0007 | about -0.0044 |
| C_f max windward | 0.036 | 0.012 | 0.013 | 0.033 |
| time per step (median) | 0.062 s | 0.051 s | 0.056 s | |
| Delta t (median) | 3.36e-3 | 3.36e-3 | 3.30e-3 | |
| wall-clock per time unit | 19 s | 16 s | 17 s | |

The two equilibrium laws behave alike: early reattachment, a weak bubble
and a windward peak at about a third of the reference. Duprat, with the
local pressure gradient, reaches the reference level of C_f in the bubble
and on the windward face and reattaches about 0.8 h further downstream,
still short of the reference.

Timings from the logs (`Total time for step`, `CFL ... dt`). The runs used
different Neko builds (Reichardt and Spalding 23 Oct, Duprat 12 Nov 2026).

## Mesh and resolution

From the logs (`nelements = 3344`, `Poly order : 8`, dealiasing on) and the
coordinates in the statistics files; the same mesh in all three runs.

- Domain L_x x L_y x L_z = 9h x 3.035h x 4.5h, periodic in x and z.
- 22 x 8 x 19 = 3344 elements, N = 8 (9 GLL points per direction and
  element): 176 x 65 x 152 = 1.74 million unique grid points (reference LES:
  512 x 256 x 256 = 33.6 million, about 19 times more).
- Mean GLL spacing: x 9h/176 = 0.051h (along the hill wall 0.035h ... 0.083h,
  longer elements on the slopes), z 4.5h/152 = 0.030h, y between the walls
  2.035h/64 = 0.032h at the crest to 3.035h/64 = 0.047h in the valley.
- Wall-normal: 8 elements over the height, wall elements 0.23h (crest) to
  0.34h (valley) high; first GLL point above the wall 0.010h ... 0.017h;
  wall-model sampling point (GLL row 3) 0.062h ... 0.109h.
- In wall units, with u_tau from C_f of the reference LES (512 x 256 x 256)
  along the hill wall, median (maximum): dx+ 15 (94), dz+ 9 (40), y1+ 5
  (14), sampling height h+ 30 (90). The maxima are at the windward peak of
  C_f; in the bubble and the valley (1 < x/h < 7) the maxima are dx+ 26,
  dz+ 15, y1+ 8.5, h+ 54. Where C_f changes sign, wall units lose their
  meaning; the medians are not affected.

Reference resolution (Gloerfelt & Cinnella 2019, Table 1, wall units along
the bottom wall, average / maximum): 512x256x256 dx+ 6 / 20, dy+ 1.0 / 2.9,
dz+ 6 / 24; 64x33x32 dx+ 33 / 101, dy+ 6.1 / 14.8, dz+ 36 / 130. The
reference is a wall-resolved LES with a compressible solver (M = 0.2,
11-point optimized finite differences, the selective filter as
regularization without explicit SGS model, "RT"); the `_M0p1` files of the
database are the finest grid at M = 0.1. Its reattachment point is 4.31 ...
4.49 on the four grids (4.305 on the finest).
