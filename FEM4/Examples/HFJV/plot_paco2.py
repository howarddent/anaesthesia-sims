"""Plots the steady PaCO2 and the CO2 removal against jet rate, from a CSV
`hfjvrun --vfile=<file>` writes (columns VA_Lmin, VCO2_mLmin, PaCO2_kPa).

The effective alveolar ventilation is uThorax's AlveolarVentHFV: Krogh's
VA = f (VT - VD) while VT > 1.2 VD, then Venegas, Hales and Strieder's
high-frequency equation VA = 0.13 (VT/VD)^1.2 f VT (J Appl Physiol
1986;60:1025). PaCO2 = 0.115 VCO2 / ((1 - FAlv) VA) (kPa, VCO2 mL/min STPD,
VA L/min), FAlv the alveolar dead space as a fraction of VA (the CSV's
FAlv column; 0 if absent).
Krogh alone, with no transport once VT < VD, is drawn dashed for comparison.

Writes <prefix>paco2.png (PaCO2 at the file's VCO2) and <prefix>vco2.png
(CO2 removed at PaCO2 5.3 kPa).

Usage: python3 plot_paco2.py <vent.csv> <out prefix> [--fmax=<per min>] (600)
       [--patient=<text>] [--setting=<text>] (title lines)
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, MUTED, GRID = '#1f1f1e', '#6b6a64', '#e4e3df'


def cross(x, y, y0):
    k = np.where((y[:-1] - y0) * (y[1:] - y0) <= 0)[0]
    if not len(k):
        return None
    k = k[0]
    return x[k] + (y0 - y[k]) * (x[k + 1] - x[k]) / (y[k + 1] - y[k])


def main():
    opts = dict(a[2:].split('=', 1) for a in sys.argv[1:] if a.startswith('--'))
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    d = np.genfromtxt(args[0], delimiter=',', names=True)
    pre = args[1]
    fmax = float(opts.get('fmax', 600))
    m = d['rate_min'] <= fmax
    f, vt, vd = d['rate_min'][m], d['VT_mL'][m], d['VD_mL'][0]
    VA, P, vco2 = d['VA_Lmin'][m], d['PaCO2_kPa'][m], d['VCO2_mLmin'][0]
    falv = d['FAlv'][0] if 'FAlv' in d.dtype.names else 0.0
    VA = (1 - falv) * VA                  # perfused share
    krogh = (1 - falv) * f * np.maximum(vt - vd, 0) / 1000
    Pk = np.where(krogh > 0, 0.115 * vco2 / np.maximum(krogh, 1e-9), np.inf)
    ft = cross(f, vt, 1.2 * vd)
    sub = (opts.get('patient', 'supine adult') + '\n'
           + opts.get('setting', '2 bar, I:E 1:1, Biro cannula')
           + '; dead space below the jet %.1f mL, alveolar %.0f %%' % (vd, 100 * falv))

    def frame(ylab, ymax, title, ly):
        fig, a = plt.subplots(figsize=(9, 5.5))
        if ft is not None:
            a.axvspan(ft, fmax, color='#f3f2ee', zorder=0)
            a.text(ft + 6, ymax * ly, 'VT < 1.2 VD (%.0f mL): Venegas\'s\nHFV equation, from %.0f /min'
                   % (1.2 * vd, ft), color=MUTED, fontsize=9, va='top')
            a.text(ft - 6, ymax * ly, 'Krogh: VA = f (VT - VD)', color=MUTED, fontsize=9, va='top', ha='right')
        a.set_xlim(0, fmax)
        a.set_ylim(0, ymax)
        a.set_xlabel('jet rate, breaths per minute')
        a.set_ylabel(ylab)
        a.grid(True, color=GRID, lw=0.8)
        a.set_axisbelow(True)
        a.spines['top'].set_visible(False)
        fig.suptitle(title + ': ' + sub, color=INK, fontsize=11)
        return fig, a

    # PaCO2 at the file's VCO2
    ym = 12
    fig, a = frame('PaCO2, kPa', ym, 'Steady PaCO2 against jet rate, VCO2 %.0f mL/min' % vco2, 0.12)
    a.axhspan(4.7, 6.0, color='#1baf7a', alpha=0.15, lw=0)
    a.text(8, 5.35, 'normal 4.7-6.0 kPa', color='#127a55', fontsize=9, va='center')
    fin = np.isfinite(Pk) & (Pk < 3 * ym)
    a.plot(f[fin], Pk[fin], color=MUTED, lw=1.2, ls=(0, (4, 3)),
           label='Krogh alone (no transport below the dead space)')
    a.plot(f, P, color='#2a78d6', lw=2.2, label='Krogh, then Venegas 1986: VA = 0.13 (VT/VD)$^{1.2}$ f VT')
    f53 = cross(f, P, 5.3)
    if f53 is not None:
        a.plot([f53], [5.3], 'o', color='#2a78d6')
        a.annotate('5.3 kPa at %.0f /min' % f53, (f53, 5.3), xytext=(-120, 35), textcoords='offset points',
                   color='#2a78d6', fontsize=9, arrowprops=dict(arrowstyle='-', color='#2a78d6', lw=0.8))
    b = a.twinx()
    b.set_ylim(0, ym * 7.50062)
    b.set_ylabel('mmHg', color=MUTED)
    b.tick_params(colors=MUTED)
    b.spines['top'].set_visible(False)
    a.legend(frameon=False, loc='upper left', bbox_to_anchor=(0.02, 0.8), fontsize=9)
    fig.tight_layout()
    fig.savefig(pre + 'paco2.png', dpi=110)
    print('Wrote', pre + 'paco2.png')

    # CO2 removed at PaCO2 5.3 kPa
    K = 5.3 / 0.115
    fig, a = frame('CO2 removal at PaCO2 5.3 kPa, mL/min (STPD)', 1100,
                   'CO2 removal against jet rate at PaCO2 5.3 kPa', 0.97)
    a.axhspan(200, 260, color='#1baf7a', alpha=0.15, lw=0)
    a.text(fmax - 10, 230, 'typical resting VCO2, ~200-260 mL/min', color='#127a55', fontsize=9,
           ha='right', va='center')
    a.plot(f, K * krogh, color=MUTED, lw=1.2, ls=(0, (4, 3)), label='Krogh alone')
    a.plot(f, K * VA, color='#2a78d6', lw=2.2, label='Krogh, then Venegas 1986')
    a.plot([0, f[0]], [0, K * VA[0]], color='#2a78d6', lw=1, ls=':')
    b = a.twinx()
    b.set_ylim(0, 1100 / K)
    b.set_ylabel('perfused alveolar ventilation, L/min (BTPS)', color=MUTED)
    b.tick_params(colors=MUTED)
    b.spines['top'].set_visible(False)
    a.legend(frameon=False, loc='upper right', bbox_to_anchor=(1, 0.82), fontsize=9)
    fig.tight_layout()
    fig.savefig(pre + 'vco2.png', dpi=110)
    print('Wrote', pre + 'vco2.png')


if __name__ == '__main__':
    main()
