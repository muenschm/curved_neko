#!/usr/bin/env python3
"""The equilibrium wall laws of Neko's `reichardt` and `spalding` wall
models in numpy, for post-processing.

Same equations as Neko's kernels (src/wall_models/bcknd/cpu/reichardt_cpu.f90
and spalding_cpu.f90), with u+ = u / u_tau and y+ = h u_tau / nu:

  Reichardt:  u+ = ln(1 + kappa y+) / kappa
                   + C (1 - exp(-y+ / B1) - (y+ / B1) exp(-y+ / B2))
  Spalding:   y+ = u+ + exp(-kappa B) (exp(kappa u+) - 1 - kappa u+
                   - (kappa u+)^2 / 2 - (kappa u+)^3 / 6)

Given the wall-parallel speed u at the distance h, u_tau is the root of

  Reichardt:  u_tau u+(h u_tau / nu) - u = 0,
  Spalding:   y+(u / u_tau) - h u_tau / nu = 0.

Both left-hand sides are monotone in u_tau (increasing and decreasing), so
the root is unique. It is found by bisection on ln(u_tau), for all nodes at
once. The kernels use Newton's method; Neko's Spalding kernel stops at a
relative change of 1e-3, so its u_tau can differ from the converged root here
by about that much.

The wall shear stress opposes the flow: its magnitude is rho u_tau^2.

Run the file directly to check it against the reference values of Neko's
Reichardt unit test (tests/unit/reichardt/test_reichardt.pf) and against
round trips through both laws.
"""
import numpy as np

# Defaults: the constants of the case files of the periodic hill
REICHARDT = {'kappa': 0.41, 'C': 7.8, 'B1': 11.0, 'B2': 3.0}
SPALDING = {'kappa': 0.41, 'B': 5.2}


def reichardt_up(yp, kappa=0.41, C=7.8, B1=11.0, B2=3.0):
    """u+ of Reichardt's law at y+."""
    return (np.log1p(kappa*yp)/kappa
            + C*(1.0 - np.exp(-yp/B1) - yp/B1*np.exp(-yp/B2)))


def spalding_yp(up, kappa=0.41, B=5.2):
    """y+ of Spalding's law at u+."""
    k = kappa*up
    return up + np.exp(-kappa*B)*(np.expm1(k) - k - k**2/2.0 - k**3/6.0)


def _bisect(g, lo, hi, n_iter=100):
    """Root of the increasing function g on [lo, hi] (arrays), by bisection
    on the logarithm. g(lo) < 0 < g(hi) must hold."""
    a, b = np.log(lo), np.log(hi)
    for _ in range(n_iter):
        m = 0.5*(a + b)
        neg = g(np.exp(m)) < 0.0
        a = np.where(neg, m, a)
        b = np.where(neg, b, m)
    return np.exp(0.5*(a + b))


def friction_velocity(model, u, h, nu, **const):
    """u_tau for the wall-parallel speed u >= 0 at distance h (scalars or
    arrays). model is 'reichardt' or 'spalding'; const overrides the
    constants of REICHARDT or SPALDING. u = 0 gives u_tau = 0."""
    u, h, nu = np.broadcast_arrays(np.asarray(u, float), np.asarray(h, float),
                                   np.asarray(nu, float))
    pos = u > 0.0
    uu, hh, nn = np.where(pos, u, 1.0), h, nu
    # bounds: far below the viscous value sqrt(u nu / h) and far above
    lo = 1e-6*np.sqrt(uu*nn/hh)
    hi = uu + np.sqrt(uu*nn/hh)
    if model == 'reichardt':
        c = {**REICHARDT, **const}
        ut = _bisect(lambda t: t*reichardt_up(hh*t/nn, **c) - uu, lo, hi)
    elif model == 'spalding':
        c = {**SPALDING, **const}
        # u+ = u / u_tau is huge near the lower bound; exp overflows to inf
        # there, which still gives the right sign
        with np.errstate(over='ignore'):
            ut = _bisect(lambda t: hh*t/nn - spalding_yp(uu/t, **c), lo, hi)
    else:
        raise ValueError(f'unknown wall law {model!r}')
    ut = np.where(pos, ut, 0.0)
    return float(ut) if ut.ndim == 0 else ut


def _check():
    # Reference values of Neko's Reichardt unit test (computed there
    # independently, double precision); u, h, nu as in the test
    cases = [(1.0, 0.05, 1e-4, {}, 7.05953285104828354e-02),
             (0.5, 0.02, 1e-4, {}, 5.57578550014589738e-02),
             (0.02, 0.002, 1e-4, {}, 3.15610366741824119e-02),
             (1.2, 0.3, 1e-5, {}, 5.10289570176366628e-02),
             (1.0, 0.05, 1e-4, {'kappa': 0.40, 'C': 7.0, 'B1': 10.0,
                                'B2': 2.5}, 7.30542442806037529e-02)]
    for u, h, nu, c, ref in cases:
        ut = friction_velocity('reichardt', u, h, nu, **c)
        print(f'reichardt u={u:<5g} h={h:<6g} nu={nu:g} {c or ""}: '
              f'u_tau = {ut:.15e}, rel. error {abs(ut - ref)/ref:.1e}')
    # Round trips: u from a chosen u_tau, then back
    rng = np.random.default_rng(1)
    ut0 = 10**rng.uniform(-3, 0, 1000)
    h = 10**rng.uniform(-3, -1, 1000)
    nu = 1.0/10595.0
    yp = h*ut0/nu
    u_r = ut0*reichardt_up(yp)
    err_r = np.abs(friction_velocity('reichardt', u_r, h, nu)/ut0 - 1).max()
    up = np.linspace(0.1, 30.0, 1000)
    yp_s = spalding_yp(up)
    ut_s = 10**rng.uniform(-3, 0, 1000)
    h_s = yp_s*nu/ut_s
    err_s = np.abs(friction_velocity('spalding', up*ut_s, h_s, nu)/ut_s
                   - 1).max()
    print(f'round trips over y+ = {yp.min():.1e}...{yp.max():.1e}: max. '
          f'rel. error reichardt {err_r:.1e}, spalding {err_s:.1e}')
    print(f'u = 0 gives u_tau = {friction_velocity("spalding", 0.0, 0.1, nu)}')


if __name__ == '__main__':
    _check()
