#!/usr/bin/env python3
"""Figures of the periodic-hill statistics against the LES of Gloerfelt &
Cinnella.

Usage:
  python3 -I ph_plots.py --ref GLOERFELT_DIR
                         --run NAME DIR START [MODEL]
                         [--run NAME DIR START [MODEL] ...]
                         [--from-time T] [--outdir DIR] [--tag TAG]
                         [--title TITLE] [--no-tau]
                         [--cf-grids all|finest] [--no-exp]
                         [--from-sampling]

GLOERFELT_DIR holds the database files Profiles_Re10595_grid*.dat and
Cf_Re10595_grid*.dat. DIR and START are as for ph_stats.py; NAME appears in
the legends. MODEL is the wall model of the run, duprat, reichardt or
spalding, for the reconstruction of C_f (see wall_summary.py); without it,
duprat is taken if the run has wall statistics with dp/ds, and otherwise the
run gets no C_f curve. The runs get the colours and line styles in the
order given (at most 4). Written to --outdir, with _TAG appended to the
names:

- profiles_u, profiles_v, profiles_upup, profiles_vpvp, profiles_upvp:
  profiles at x/h = 0.05, 0.5, 1, 2, ..., 8, drawn as x/h + scale * quantity
  over the hill (same scales as in the report), legend below the figure.
  With --from-sampling, the profiles of the runs are drawn only between the
  wall-model sampling points of the hill and of the top wall (GLL row 3 of
  the wall elements, as in the case files); the reference stays complete.
  Below the sampling point the LES velocity of a wall-modelled run is not
  a prediction of the model: the wall-stress condition leaves the
  wall-parallel velocity at the wall free, so it is not zero there. In the
  recirculation zone this near-wall backflow shifts the curves (drawn at
  x/h + scale * u) upstream, where they can overlap the hill;
- cf_bottom: C_f along the hill wall (legend below the figure): the four
  reference grids (--cf-grids finest: only 512x256x256, as for the
  profiles), the experimental reattachment point of Rapp & Manhart (2011),
  x/h = 4.21 (--no-exp leaves it out), and for every run
  with a MODEL C_f of its wall law on the mean flow (in the run's line
  style) and, if the run
  has wall statistics, sign(u_t) <|tau_w|> (dotted; --no-tau leaves these
  out, for a less crowded figure), see wall_summary.py;
- hplus_bottom: the sampling height of the wall model in wall units,
  h+ = h u_tau / nu, along the hill wall, for every run with a MODEL, with
  u_tau from the C_f of cf_bottom (wall law on the mean flow,
  u_tau = sqrt(|C_f| / 2)); for comparison h+ with u_tau of the finest
  reference grid. h is the wall-normal distance of the sampling point (GLL
  row 3 of the wall elements) and the same for all runs on the same mesh.
  Mean flow, not the mean of the instantaneous h+;
- wall_alpha_dpds: <alpha> and <dp/ds> along the hill wall (Duprat runs
  only; not written without one).
"""
import argparse
import glob
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ph_io import LX, LY, combine, hill_height, stats_files  # noqa: E402
from ph_io import wall_fields  # noqa: E402
from ph_stats import profiles  # noqa: E402
from wall_summary import cf_model, u_tangential, wall_nodes  # noqa: E402

XS = [0.05, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0]
# colour and line style per run, in this order (validated categorical
# palette; the line style is the second encoding)
STYLES = [('#2a78d6', '-'), ('#eb6834', '--'), ('#1baf7a', '-.'),
          ('#eda100', ':')]
REF_GRIDS = ['512x256x256', '256x128x128', '128x64x64', '64x33x32']
REF_GREYS = ['#000000', '#555555', '#999999', '#cccccc']
X_EXP = 4.21          # reattachment point of Rapp & Manhart
RE = 10595.0
JS = 3                # sampling row, as in the case file
# quantity: (column in the profile CSV of ph_stats, column in the reference
# file, sign, scale, axis label)
QUANT = {'u': (2, 1, 1.0, 0.8, r'x/h + 0.8 $\cdot\ \langle u\rangle/U_b$'),
         'v': (3, 2, 1.0, 5.0, r'x/h + 5 $\cdot\ \langle v\rangle/U_b$'),
         'upup': (4, 3, 1.0, 10.0,
                  r"x/h + 10 $\cdot\ \langle u'u'\rangle/U_b^2$"),
         'vpvp': (5, 4, 1.0, 20.0,
                  r"x/h + 20 $\cdot\ \langle v'v'\rangle/U_b^2$"),
         'upvp': (7, 5, -1.0, 20.0,
                  r"x/h + 20 $\cdot\ -\langle u'v'\rangle/U_b^2$")}


def read_zones(path):
    """The zones of a Tecplot-style ASCII file as a list of arrays."""
    zones, cur = [], None
    for line in open(path):
        s = line.strip()
        if s.startswith('ZONE'):
            cur = []
            zones.append(cur)
        elif cur is not None and s and (s[0].isdigit() or s[0] in '-.'):
            cur.append([float(v) for v in s.split()])
    return [np.array(z) for z in zones]


def hill_patch(ax):
    xs = np.linspace(0.0, LX, 901)
    hs = np.array([hill_height(x) for x in xs])
    ax.fill_between(xs, 0.0, hs, color='#d9d9d9', zorder=0)
    ax.plot(xs, hs, color='k', lw=0.8)
    ax.axhline(LY, color='k', lw=0.8)


def plot_profiles(q, ref, runs, title, path, cut=False):
    col, rcol, sign, scale, label = QUANT[q]
    fig, ax = plt.subplots(figsize=(11, 4.2))
    hill_patch(ax)
    for x in XS:
        ax.axvline(x, color='#bbbbbb', lw=0.5, ls=':', zorder=0)
    for k, (x, z) in enumerate(zip(XS, ref)):
        ax.plot(x + scale*sign*z[:, rcol], z[:, 0], color='k', lw=1.0,
                label='Gloerfelt & Cinnella 512x256x256' if k == 0 else None)
    for (name, run), (c, ls) in zip(runs, STYLES):
        p = run['prof']
        for k, x in enumerate(XS):
            m = p[:, 0] == x
            if cut:
                # only between the sampling points of the two walls
                m &= (p[:, 1] >= np.interp(x, *run['samp_bot'])) & \
                    (p[:, 1] <= np.interp(x, *run['samp_top']))
            ax.plot(x + scale*sign*p[m, col], p[m, 1], color=c, ls=ls,
                    lw=1.6, label=name if k == 0 else None)
    ax.set_xlim(-0.2, LX + 0.5)
    ax.set_ylim(0.0, LY + 0.05)
    ax.set_xlabel(label)
    ax.set_ylabel('y/h')
    ax.set_title(title, fontsize=10)
    # legend in one row below the x label, so it covers no profile
    n = 1 + len(runs)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=n,
              fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)


def legend_below(ax, rows, y=-0.12):
    """Legend below the axes with the given rows of (handle, label): one
    row per list, at most 4 columns (as wide as the axes), longer lists
    wrap. matplotlib fills a legend column by column, so the entries are
    padded with blanks and interleaved."""
    ncol = min(4, max(len(r) for r in rows))
    grid = []
    for r in rows:
        for k in range(0, len(r), ncol):
            part = r[k:k + ncol]
            grid.append(part + [(plt.Line2D([], [], alpha=0.0), '')]
                        * (ncol - len(part)))
    entries = [grid[i][j] for j in range(ncol) for i in range(len(grid))]
    ax.legend([h for h, _ in entries], [lab for _, lab in entries],
              loc='upper center', bbox_to_anchor=(0.5, y), ncol=ncol,
              fontsize=9, frameon=False)


def plot_cf(refdir, runs, title, path, tau=True, grids=REF_GRIDS,
            exp=True):
    fig, ax = plt.subplots(figsize=(10, 5))
    refs, models = [], []        # legend rows: reference, runs
    for g, grey in zip(REF_GRIDS, REF_GREYS):
        if g not in grids:
            continue
        f = os.path.join(refdir, f'Cf_Re10595_grid{g}.dat')
        if os.path.exists(f):
            z = read_zones(f)[0]
            h, = ax.plot(z[:, 0], z[:, 1], color=grey, lw=1.0)
            refs.append((h, f'Gloerfelt & Cinnella {g}'))
    for (name, run), (c, ls) in zip(runs, STYLES):
        if run.get('cf_model') is not None:
            # the model is not repeated in the label if the name has it
            lab = name if run['model'].lower() in name.lower() else \
                f'{name}, {run["model"]} law on mean flow'
            h, = ax.plot(run['xw'], run['cf_model'], color=c, ls=ls, lw=1.8)
            models.append((h, lab))
        if tau and run.get('cf_tau') is not None:
            h, = ax.plot(run['xw'], run['cf_tau'], color=c, ls=':', lw=1.0)
            models.append(
                (h, fr'{name}, sign$\cdot\langle|\tau_w|\rangle$'))
    if exp:
        h = ax.axvline(X_EXP, color='m', ls=':', lw=1.0)
        models.append((h, f'exp. reattachment {X_EXP}'))
    ax.axhline(0.0, color='k', lw=0.6)
    ax.set_xlim(0.0, LX)
    ax.set_xlabel('x/h')
    ax.set_ylabel(r'$C_f$')
    ax.set_title(title, fontsize=10)
    # legend below the figure: the reference grids in the first row, the
    # runs and the experimental reattachment point in the next; a single
    # row if everything fits into one
    rows = [refs + models] if len(refs) + len(models) <= 4 else \
        [r for r in (refs, models) if r]
    legend_below(ax, rows)
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)


def plot_wall(runs, title, path):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    for (name, run), (c, ls) in zip(runs, STYLES):
        if run.get('alpha') is None:
            continue
        a1.plot(run['xw'], run['alpha'], color=c, ls=ls, lw=1.6, label=name)
        a2.plot(run['xw'], run['dpds'], color=c, ls=ls, lw=1.6, label=name)
    a1.set_ylabel(r'$\langle\alpha\rangle$')
    a2.set_ylabel(r'$\langle\partial p/\partial s\rangle$')
    a2.axhline(0.0, color='k', lw=0.6)
    a2.set_xlabel('x/h (hill wall)')
    a2.set_xlim(0.0, LX)
    a1.set_title(title, fontsize=10)
    a1.legend(fontsize=8)
    a2.legend(fontsize=8, loc='lower left')
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_hplus(refdir, runs, title, path):
    """h+ of the sampling point along the hill wall."""
    fig, ax = plt.subplots(figsize=(10, 5))
    refs, models = [], []        # legend rows: reference, runs
    f = os.path.join(refdir, f'Cf_Re10595_grid{REF_GRIDS[0]}.dat')
    if os.path.exists(f):
        # same h (first run), u_tau of the reference LES
        z = read_zones(f)[0]
        run = runs[0][1]
        ut = np.sqrt(np.abs(np.interp(run['xw'], z[:, 0], z[:, 1]))/2.0)
        h, = ax.plot(run['xw'], run['h']*ut*RE, color='k', lw=1.0)
        refs.append((h, r'WMLES mesh, $u_\tau$ from $C_f$ of Gloerfelt '
                     f'& Cinnella {REF_GRIDS[0]}'))
    for (name, run), (c, ls) in zip(runs, STYLES):
        if run.get('cf_model') is None:
            continue
        ut = np.sqrt(np.abs(run['cf_model'])/2.0)
        h, = ax.plot(run['xw'], run['h']*ut*RE, color=c, ls=ls, lw=1.8)
        models.append((h, fr'{name}: $h^+$ with $u_\tau$ of the model'))
    ax.set_xlim(0.0, LX)
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel('x/h')
    ax.set_ylabel(r'$h^+ = h\,u_\tau/\nu$ (sampling point)')
    ax.set_title(title, fontsize=10)
    legend_below(ax, [r for r in (refs, models) if r])
    fig.tight_layout()
    fig.savefig(path, dpi=150, bbox_inches='tight')
    plt.close(fig)


def load_run(d, start, from_time, model=None):
    """Profiles and wall quantities of one run; model as for --run."""
    geo, mean, _, _ = combine(stats_files(d), start, from_time)
    run = {'prof': profiles(geo, mean, XS)}
    nodes = wall_nodes(geo, JS)
    run['xw'] = nodes['x']
    run['h'] = nodes['h']          # wall-normal distance of the sampling point
    # sampling points of the wall model: GLL row JS of the wall elements,
    # counted from the hill and from the top wall, as functions of x
    X, Y, e, i = geo['x'], geo['y'], nodes['e'], nodes['i']
    o = np.argsort(X[e, JS, i])
    run['samp_bot'] = (X[e, JS, i][o], Y[e, JS, i][o])
    top = np.all(np.abs(Y[:, -1, :] - LY) < 1e-5, axis=1)
    xt, yt = X[top][:, -1 - JS, :].ravel(), Y[top][:, -1 - JS, :].ravel()
    o = np.argsort(xt)
    run['samp_top'] = (xt[o], yt[o])
    ut = u_tangential(nodes, mean, JS)
    wmean = None
    if glob.glob(os.path.join(d, 'wall_stats2d*.f[0-9]*')):
        _, wmean, _, _ = combine(stats_files(d, 'wall_stats2d'), start,
                                 from_time, names=wall_fields)
        run['cf_tau'] = 2.0*np.sign(ut)*wmean['tau'][e, 0, i]
        if 'dpds' in wmean:
            run['alpha'] = wmean['alpha'][e, 0, i]
            run['dpds'] = wmean['dpds'][e, 0, i]
    if model is None and wmean is not None and 'dpds' in wmean:
        model = 'duprat'
    if model == 'duprat' and (wmean is None or 'dpds' not in wmean):
        raise SystemExit(f'{d}: duprat needs wall_stats2d with duprat_dpds')
    if model is not None:
        run['model'] = model.capitalize()
        run['cf_model'] = cf_model(nodes, ut, wmean, 1.0/RE, model)
    return run


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--ref', required=True)
    ap.add_argument('--run', nargs='+', action='append', required=True,
                    metavar='NAME DIR START [MODEL]',
                    help='MODEL: duprat, reichardt or spalding')
    ap.add_argument('--from-time', type=float, default=None)
    ap.add_argument('--outdir', default='.')
    ap.add_argument('--tag', default='')
    ap.add_argument('--title', default='')
    ap.add_argument('--cf-grids', choices=['all', 'finest'], default='all',
                    help='reference grids in cf_bottom (finest: 512x256x256)')
    ap.add_argument('--no-exp', action='store_true',
                    help='no experimental reattachment point in cf_bottom')
    ap.add_argument('--from-sampling', action='store_true',
                    help='profiles of the runs only between the sampling '
                    'points of the wall model')
    ap.add_argument('--no-tau', action='store_true',
                    help='no sign(u_t) <|tau_w|> curves in cf_bottom')
    args = ap.parse_args()
    if len(args.run) > len(STYLES):
        raise SystemExit(f'at most {len(STYLES)} runs')
    runs = []
    for r in args.run:
        if len(r) not in (3, 4) or (len(r) == 4 and r[3] not in
                                    ('duprat', 'reichardt', 'spalding')):
            raise SystemExit(f'--run {" ".join(r)}: expected NAME DIR START '
                             '[duprat|reichardt|spalding]')
        name, d, start = r[:3]
        st = [float(v) for v in start.split(',')]
        runs.append((name, load_run(d, st, args.from_time,
                                    r[3] if len(r) == 4 else None)))
        print(f'read {name}')
    ref = read_zones(os.path.join(args.ref,
                                  'Profiles_Re10595_grid512x256x256.dat'))
    os.makedirs(args.outdir, exist_ok=True)
    tag = f'_{args.tag}' if args.tag else ''
    for q in QUANT:
        plot_profiles(q, ref, runs, args.title,
                      os.path.join(args.outdir, f'profiles_{q}{tag}.png'),
                      cut=args.from_sampling)
    plot_cf(args.ref, runs, args.title,
            os.path.join(args.outdir, f'cf_bottom{tag}.png'),
            tau=not args.no_tau, exp=not args.no_exp,
            grids=REF_GRIDS[:1] if args.cf_grids == 'finest' else REF_GRIDS)
    if any(run.get('cf_model') is not None for _, run in runs):
        plot_hplus(args.ref, runs, args.title,
                   os.path.join(args.outdir, f'hplus_bottom{tag}.png'))
    if any(run.get('alpha') is not None for _, run in runs):
        plot_wall(runs, args.title,
                  os.path.join(args.outdir, f'wall_alpha_dpds{tag}.png'))
    print(f'figures written to {args.outdir}')


if __name__ == '__main__':
    main()
