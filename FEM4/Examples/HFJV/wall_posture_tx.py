#!/usr/bin/env python3
"""The abdominal wall's resting tension, upright and supine, in a TRANSVERSE
section at the umbilicus (scoping, 2026-12-07). The companion of
wall_posture.py (the sagittal section), whose header has the hypothesis, the
wall's law and the remodelling assumption; this uses its wall and constants.

What the sagittal section cannot show is here: supine, the contents spread
sideways into the flanks, which lowers the front of the abdomen and slackens
the anterior wall.

THE SECTION. A slab of length LZ along the body. x runs across, y up from
the back when supine.
  - Rigid: the back (spine, loin muscles, on the table), a plate of width B
    between the posterior axillary lines.
  - The wall: one membrane from one edge of the plate round the flanks and
    the front to the other, slack length l0, uniform tension T, mass MWALL.
  - Contents: Vc = LZ (area inside) + Vdi, Vdi the volume the diaphragm has
    moved cranially from the chest's relaxed position.
  - The chest: Pdi = (E0/c) sinh(c Vdi) (wall_posture.py's exponential, made
    to stiffen on inflation too).
  Upright, gravity is along the body: the pressure is uniform in the section,
  pu, so the wall is a circular arc with T = pu R, and the diaphragm, HUP
  above the section, sees Pdi = pu - Rho g HUP. Supine: p = p0 - Rho g y
  (p0 at the back), the wall's weight pressing in, and Pdi = p0 - Rho g YDI.
  The supine wall may overhang the plate's edges (the flanks); it is not
  stopped by the table.

REMODELLING as in wall_posture.py: upright the wall carries TH, which sets
l0; "no remodelling" gives everyone the smallest subject's l0.

OUTPUT per contents volume: upright pressure and girth; supine tension,
strain, the front's height above the back, the width (spread), the
diaphragm's position, and the two volume elastances, the wall's (d p0 /
d volume, the diaphragm held) and the chest's.

  python wall_posture_tx.py [--plot=out.png] [--th=<N/m>] [--mwall=<kg/m2>]
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, brentq
import wall_posture as wp
from wall_posture import G, RHO, CMH2O, E0, CCHEST, KWALL, BWALL, TMIN, wall_T, wall_strain

TH, MWALL = wp.TH, wp.MWALL
B = 0.30        # m, the back plate
LZ = 0.32       # m, the slab
HUP = 0.21      # m, diaphragm's centroid above the section, upright
YDI = 0.09      # m, diaphragm's centroid above the back, supine


def chest_P(V):
    return E0 / CCHEST * np.sinh(CCHEST * V)


def chest_E(V):
    return E0 * np.cosh(CCHEST * V)


def arc(alpha):
    """Circular arc on the chord B with half-angle alpha: R, length, area."""
    R = B / (2 * np.sin(alpha))
    return R, 2 * R * alpha, R * R * (alpha - np.sin(alpha) * np.cos(alpha))


def upright(Vc, l0=None):
    """T = TH (remodelled) or the wall's law on l0. Returns a dict."""
    def state(alpha):
        R, ln, A = arc(alpha)
        T = TH if l0 is None else wall_T(ln / l0 - 1)
        pu = T / R
        Vdi = Vc - LZ * A
        return R, ln, A, T, pu, Vdi

    def f(alpha):
        R, ln, A, T, pu, Vdi = state(alpha)
        return (pu - RHO * G * HUP - chest_P(Vdi)) / 1000
    al = brentq(f, 0.02, np.pi - 0.02, xtol=1e-13)
    R, ln, A, T, pu, Vdi = state(al)
    return dict(alpha=al, R=R, l=ln, A=A, T=T, pu=pu, Vdi=Vdi)


def shape(phi0, ln, T, p0, n=0):
    """The supine wall from the plate's left edge. Returns the end's x, y and
    the area inside (or n points of the curve)."""
    def rhs(s, y):
        _, h, phi, _ = y
        p = p0 - RHO * G * h - MWALL * G * np.cos(phi)
        return [np.cos(phi), np.sin(phi), -p / T, h * np.cos(phi)]
    sol = solve_ivp(rhs, [0, ln], [0, 0, phi0, 0], rtol=1e-9, atol=1e-11,
                    dense_output=n > 0, max_step=ln / 60)
    if n:
        return sol.sol(np.linspace(0, ln, n))
    return sol.y[0, -1], sol.y[1, -1], sol.y[3, -1]


def unpack(x):
    return x[0], x[1] * B, np.exp(x[2]) * 100, x[3] * 1000, x[4] * 1e-3


def supine(Vc, l0, guess=None):
    def res(x):
        phi0, ln, T, p0, Vdi = unpack(x)
        ex, ey, A = shape(phi0, ln, T, p0)
        return [(ex - B) / B, ey / B, (LZ * A + Vdi - Vc) / 1e-3,
                (p0 - RHO * G * YDI - chest_P(Vdi)) / 1000,
                np.log(T / wall_T(ln / l0 - 1))]
    guesses = [] if guess is None else [guess]
    for al in (0.6, 1.0, 1.4, 1.8, 2.2):
        R, ln, A = arc(al)
        guesses.append([al, ln / B, 0.0, 1.5, 0.8])
        guesses.append([al, ln / B, -1.0, 1.0, 0.5])
    best = None
    for g in guesses:
        s = least_squares(res, g, xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=400)
        if best is None or s.cost < best.cost:
            best = s
        if best.cost < 1e-16:
            break
    if best.cost > 1e-12:
        raise RuntimeError('no supine state: Vc %.1f L, residual %.1e' % (Vc * 1e3, best.cost))
    phi0, ln, T, p0, Vdi = unpack(best.x)
    st = dict(phi0=phi0, l=ln, T=T, p0=p0, Vdi=Vdi, x=best.x, e=ln / l0 - 1)
    c = shape(phi0, ln, T, p0, n=400)
    st['height'] = c[1].max()
    st['width'] = c[0].max() - c[0].min()
    st['A'] = c[3][-1]
    return st


def wall_elastance(st, l0):
    """d p0 / d(volume inside), the diaphragm held, Pa/m3."""
    def state(dV):
        def res(x):
            phi0, ln, T, p0 = x[0], x[1] * B, np.exp(x[2]) * 100, x[3] * 1000
            ex, ey, A = shape(phi0, ln, T, p0)
            return [(ex - B) / B, ey / B, (LZ * (A - st['A']) - dV) / 1e-3,
                    np.log(T / wall_T(ln / l0 - 1))]
        s = least_squares(res, st['x'][:4], xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=200)
        return s.x[3] * 1000
    dV = 20e-6
    return (state(dV) - state(-dV)) / (2 * dV)


def main():
    plot = [a[7:] for a in sys.argv[1:] if a.startswith('--plot=')]
    vols = [9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]
    print('Wall: T = %.0f + (%.0f/%.0f)(exp(%.0f e) - 1) N/m, %.0f kg/m2; homeostatic tension upright %.0f N/m (strain %.3f)'
          % (TMIN, KWALL, BWALL, BWALL, MWALL, TH, wall_strain(TH)))
    print('Back plate %.0f mm, slab %.0f mm; chest %.0f cmH2O/L at its relaxed volume'
          % (B * 1e3, LZ * 1e3, E0 / CMH2O * 1e-3))
    hdr = (' Vc L | upright: T N/m pu cmH2O Vdi mL wall mm | supine: T N/m strain %  front mm width mm  p0 cmH2O Vdi mL'
           ' | E wall  E chest cmH2O/L')
    keep = {}
    for title, fixed in (('The wall remodelled to the upright load', False),
                         ('No remodelling: the 9 L subject\'s wall in everyone', True)):
        print('\n' + title)
        print(hdr)
        gs = None
        l0f = None
        for V in vols:
            try:
                up = upright(V * 1e-3, l0f if fixed else None)
                l0 = l0f if (fixed and l0f) else up['l'] / (1 + wall_strain(up['T']))
                if fixed and l0f is None:
                    l0f = l0
                su = supine(V * 1e-3, l0, gs)
                ew = wall_elastance(su, l0)
            except (RuntimeError, ValueError) as err:
                print('%5.1f | %s' % (V, err))
                gs = None
                continue
            gs = su['x']
            print('%5.1f | %14.0f %8.1f %6.0f %7.0f | %13.1f %8.1f %9.0f %8.0f %9.1f %6.0f | %6.1f %7.1f'
                  % (V, up['T'], up['pu'] / CMH2O, up['Vdi'] * 1e6, up['l'] * 1e3,
                     su['T'], 100 * su['e'], su['height'] * 1e3, su['width'] * 1e3,
                     su['p0'] / CMH2O, su['Vdi'] * 1e6,
                     ew / CMH2O * 1e-3, chest_E(su['Vdi']) / CMH2O * 1e-3))
            if not fixed:
                keep[V] = (up, su)
    if plot:
        draw(plot[0], keep)


def draw(fn, keep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pick = [v for v in (10.0, 13.0, 16.0) if v in keep]
    cols = ['#257de0', '#f47230', '#00b894']
    fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.4), constrained_layout=True, sharey=True)
    for ax, ttl in ((axs[0], 'Upright (uniform pressure in the section)'),
                    (axs[1], 'Supine, relaxed (gravity towards the back)')):
        for V, c in zip(pick, cols):
            up, su = keep[V]
            if ax is axs[0]:
                th = np.linspace(-up['alpha'], up['alpha'], 200)
                x = up['R'] * np.sin(th)
                y = up['R'] * (np.cos(th) - np.cos(up['alpha']))
                T = up['T']
            else:
                cc = shape(su['phi0'], su['l'], su['T'], su['p0'], n=300)
                x, y, T = cc[0] - B / 2, cc[1], su['T']
            ax.plot(1000 * x, 1000 * y, color=c, lw=2,
                    label='%.0f L of contents: wall tension %.0f N/m' % (V, T))
        ax.plot([-500 * B, 500 * B], [0, 0], color='0.35', lw=3, solid_capstyle='butt')
        ax.set_title(ttl, fontsize=10)
        ax.set_xlabel('across the body, mm (the back plate in grey)')
        ax.set_aspect('equal')
        ax.set_ylim(-20, 330)
        ax.legend(fontsize=8, frameon=False, loc='upper right')
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
    axs[0].set_ylabel('anterior to the back, mm')
    fig.savefig(fn, dpi=130)
    print('Wrote', fn)


if __name__ == '__main__':
    main()
