#!/usr/bin/env python3
"""The anterior abdominal wall's resting tension, upright and supine: a
sagittal-section "bag of fluid" calculation (scoping, 2026-12-07).

The hypothesis (the user's): in the obese the wall is stretched, and grows,
to carry the contents when upright (they hang forwards and downwards on
it). Supine and relaxed, the contents fall back onto the spine and up
against the diaphragm, the wall is unloaded and goes slack, so it is soft;
the diaphragm is loaded and pushed into the chest, so it is stiff.

THE SECTION. A slab of width W (plane strain; the wall is a cylinder, so
tensions are about twice a doubly curved wall's). z runs cranially, u
anteriorly from the wall's chord.
  - Rigid: the back, the pelvis and the rib cage: a box of volume VBox
    between them and the chord from pubis to xiphoid (length L).
  - The wall: a membrane on that chord, of slack length l0, uniform tension
    T, mass MWall per area. Along it (arc s, slope angle phi)
        T dphi/ds = -(p - weight's normal part),
    p the contents' hydrostatic pressure at that point.
  - The contents: incompressible, density Rho, volume Vc:
        Vc = VBox + W (area under the wall) + Vdi.
  - The diaphragm: a piston; Vdi is the volume it has moved cranially from
    the chest's relaxed position. The abdominal pressure at its centroid is
    the chest's (lung and rib cage, relaxed) recoil
        Pdi = (E0/c) (exp(c Vdi) - 1),
    stiffening as the lung volume falls.
  Upright, gravity is along -z: p = px + Rho g (zx - z), px at the xiphoid,
  and Pdi = px - Rho g HDome. Supine, along -u: p = pH - Rho g u, pH at the
  chord's level, and Pdi = pH + Rho g DDome.

THE WALL'S LAW. T = TMin + (k/b)(exp(b e) - 1) for strain e = l/l0 - 1 >= 0,
and T = TMin exp(k e / TMin) when slack (e < 0), so that a slack wall keeps
a small tension and the law is smooth. Its incremental stiffness is
k + b (T - TMin).

REMODELLING (the assumption on trial). The wall grows until, upright, it
carries the homeostatic tension TH: for each Vc the upright shape is found
with T = TH and l0 is set from it. The alternative, "no remodelling", gives
everyone the slim subject's l0.

OUTPUT. For each contents volume: upright and supine tension, strain,
pressures and diaphragm position, and the two quasi-static volume
elastances the vibration sees supine: the wall's, d pH / d(volume under the
wall) at fixed Vdi, and the diaphragm's, d Pdi / d Vdi.

Every number below is a round assumed value, not a measurement.

  python wall_posture.py [--plot=out.png] [--th=<N/m>] [--mwall=<kg/m2>]
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

G = 9.81
RHO = 1000.0          # kg/m3
CMH2O = 98.0665       # Pa
W = 0.28              # m, slab width
L = 0.32              # m, pubis to xiphoid
VBOX = 9.0e-3         # m3, cavity with a flat wall and the chest relaxed
HDOME = 0.05          # m, diaphragm's centroid above the xiphoid (upright)
DDOME = 0.10          # m, diaphragm's centroid below the chord (supine)
E0 = 10 * CMH2O / 1e-3   # Pa/m3, chest's elastance at its relaxed volume
CCHEST = 1.0 / 1e-3      # 1/m3, its stiffening as the lung empties
KWALL = 500.0         # N/m, wall's initial stiffness
BWALL = 15.0          # its exponential stiffening
TMIN = 5.0            # N/m, a slack wall's tension
TH = 300.0            # N/m, homeostatic tension upright
MWALL = 30.0          # kg/m2

for a in sys.argv[1:]:
    if a.startswith('--th='): TH = float(a[5:])
    if a.startswith('--mwall='): MWALL = float(a[8:])


def wall_T(e):
    if e >= 0:
        return TMIN + KWALL / BWALL * np.expm1(BWALL * e)
    return TMIN * np.exp(KWALL * e / TMIN)


def wall_strain(T):
    if T >= TMIN:
        return np.log1p((T - TMIN) * BWALL / KWALL) / BWALL
    return TMIN / KWALL * np.log(T / TMIN)


def chest_P(V):
    return E0 / CCHEST * np.expm1(CCHEST * V)


def shape(phi0, ln, T, pref, upright, dense=False):
    """Integrate the wall from the pubis (z = 0, u = 0). Returns the end's
    z and u and the area under it (or the curve)."""
    def rhs(s, y):
        z, u, phi, _ = y
        if upright:
            p = pref + RHO * G * (L - z) + MWALL * G * np.sin(phi)
        else:
            p = pref - RHO * G * u - MWALL * G * np.cos(phi)
        return [np.cos(phi), np.sin(phi), -p / T, u * np.cos(phi)]
    sol = solve_ivp(rhs, [0, ln], [0, 0, phi0, 0], rtol=1e-9, atol=1e-11,
                    dense_output=dense, max_step=ln / 50)
    if dense:
        s = np.linspace(0, ln, 200)
        return sol.sol(s)
    return sol.y[0, -1], sol.y[1, -1], sol.y[3, -1]


def solve(Vc, upright, l0=None, guess=None):
    """The resting state. Upright with l0 None: T = TH (remodelled).
    Unknowns: phi0, l, T, pref (Pa), Vdi (m3), scaled."""
    def unpack(x):
        return x[0], x[1] * L, np.exp(x[2]) * 100, x[3] * 1000, x[4] * 1e-3

    def res(x):
        phi0, ln, T, pref, Vdi = unpack(x)
        z, u, area = shape(phi0, ln, T, pref, upright)
        pdi = pref - RHO * G * HDOME if upright else pref + RHO * G * DDOME
        r = [(z - L) / L, u / L,
             (VBOX + W * area + Vdi - Vc) / 1e-3,
             (pdi - chest_P(Vdi)) / 1000]
        if l0 is None:
            r.append(np.log(T / TH))
        else:
            r.append(np.log(T / wall_T(ln / l0 - 1)))
        return r
    if guess is None:
        guess = [0.3, 1.02, np.log(TH / 100), 0.5, 0.0]
    best = None
    for g in (guess, [0.6, 1.1, 0, 0.5, 0.5], [0.1, 1.005, 1, 0.2, -0.5],
              [1.0, 1.3, 0, 1.0, 1.0], [0.05, 1.001, -2, 0.3, 0.5]):
        s = least_squares(res, g, xtol=1e-13, ftol=1e-13, gtol=1e-13)
        if best is None or s.cost < best.cost:
            best = s
        if best.cost < 1e-16:
            break
    if best.cost > 1e-12:
        raise RuntimeError('no resting state: Vc %.1f L, residual %.1e' % (Vc * 1e3, best.cost))
    phi0, ln, T, pref, Vdi = unpack(best.x)
    return dict(phi0=phi0, l=ln, T=T, pref=pref, Vdi=Vdi, x=best.x,
                e=None if l0 is None else ln / l0 - 1)


def wall_elastance(st, l0):
    """Supine, d pH / d(volume under the wall), Pa/m3: the wall alone, the
    diaphragm held."""
    def state(dV):
        def res(x):
            phi0, ln, T, pref = x[0], x[1] * L, np.exp(x[2]) * 100, x[3] * 1000
            z, u, area = shape(phi0, ln, T, pref, False)
            return [(z - L) / L, u / L, (W * (area - area0) - dV) / 1e-3,
                    np.log(T / wall_T(ln / l0 - 1))]
        s = least_squares(res, st['x'][:4], xtol=1e-14, ftol=1e-14, gtol=1e-14)
        return s.x[3] * 1000
    _, _, area0 = shape(st['phi0'], st['l'], st['T'], st['pref'], False)
    dV = 20e-6
    return (state(dV) - state(-dV)) / (2 * dV)


def run(Vc, l0_fixed=None, gu=None, gs=None):
    up = solve(Vc, True, l0=l0_fixed, guess=gu)
    l0 = l0_fixed if l0_fixed is not None else up['l'] / (1 + wall_strain(TH))
    su = solve(Vc, False, l0=l0, guess=gs)
    su['Ewall'] = wall_elastance(su, l0)
    su['Edi'] = E0 * np.exp(CCHEST * su['Vdi'])
    return up, su, l0


def main():
    plot = [a[7:] for a in sys.argv[1:] if a.startswith('--plot=')]
    vols = [9.0, 10.0, 11.0, 12.0, 13.0, 14.0, 15.0, 16.0]
    print('Wall: T = %.0f + (%.0f/%.0f)(exp(%.0f e) - 1) N/m, %.0f kg/m2; homeostatic tension upright %.0f N/m (strain %.3f)'
          % (TMIN, KWALL, BWALL, BWALL, MWALL, TH, wall_strain(TH)))
    print('Box %.1f L, chord %.0f mm, slab %.0f mm; chest %.0f cmH2O/L at its relaxed volume'
          % (VBOX * 1e3, L * 1e3, W * 1e3, E0 / CMH2O * 1e-3))
    hdr = (' Vc L | upright: T N/m  px cmH2O  Vdi mL  bulge L | supine:  T N/m  strain %   pH cmH2O  Vdi mL  bulge L'
           ' | E wall  E dia cmH2O/L | k wall N/m')
    keep = {}
    for title, fixed in (('The wall remodelled to the upright load', False),
                         ('No remodelling: the 9 L subject\'s wall in everyone', True)):
        print('\n' + title)
        print(hdr)
        gu = gs = None
        l0f = None
        for V in vols:
            try:
                up, su, l0 = run(V * 1e-3, l0f if fixed else None, gu, gs)
            except RuntimeError as err:
                print('%5.1f | %s' % (V, err))
                continue
            if fixed and l0f is None:
                l0f = l0
            gu, gs = up['x'], su['x']
            _, _, au = shape(up['phi0'], up['l'], up['T'], up['pref'], True)
            _, _, asu = shape(su['phi0'], su['l'], su['T'], su['pref'], False)
            kw = KWALL + BWALL * (su['T'] - TMIN) if su['e'] >= 0 else KWALL * su['T'] / TMIN
            print('%5.1f | %14.0f %9.1f %7.0f %8.2f | %13.1f %9.1f %10.1f %7.0f %8.2f | %6.1f %6.1f          | %6.0f'
                  % (V, up['T'], up['pref'] / CMH2O, up['Vdi'] * 1e6, W * au * 1e3,
                     su['T'], 100 * su['e'], su['pref'] / CMH2O, su['Vdi'] * 1e6, W * asu * 1e3,
                     su['Ewall'] / CMH2O * 1e-3, su['Edi'] / CMH2O * 1e-3, kw))
            if not fixed:
                keep[V] = (up, su)
    if plot:
        draw(plot[0], keep)


def draw(fn, keep):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pick = [v for v in (10.0, 13.0, 16.0) if v in keep]
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
    cols = ['#257de0', '#f47230', '#00b894']
    for ax, idx, upright, ttl in ((axs[0], 0, True, 'Upright (gravity towards the pelvis)'),
                                  (axs[1], 1, False, 'Supine, relaxed (gravity towards the back)')):
        for V, c in zip(pick, cols):
            st = keep[V][idx]
            y = shape(st['phi0'], st['l'], st['T'], st['pref'], upright, dense=True)
            ax.plot(1000 * y[0], 1000 * y[1], color=c, lw=2,
                    label='%.0f L of contents: wall tension %.0f N/m' % (V, st['T']))
        ax.plot([0, 1000 * L], [0, 0], color='0.5', lw=1, ls='--')
        ax.set_title(ttl, fontsize=10)
        ax.set_xlabel('pubis  ->  xiphoid, mm')
        ax.set_ylabel('anterior to the chord, mm')
        ax.set_aspect('equal')
        ax.set_ylim(-30, 190)
        ax.legend(fontsize=8, frameon=False, loc='upper right')
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
    fig.savefig(fn, dpi=130)
    print('Wrote', fn)


if __name__ == '__main__':
    main()
