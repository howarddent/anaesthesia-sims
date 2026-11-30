"""Head-up tilt in the obese torso (1.80 m, 120 kg, 40 % fat): minute volume,
frequency response, resonance and damping at 0, 5, 10 and 15 degrees.

Reads, from mesh/, what these wrote (tilt 5, 10, 15; without --tilt for 0):
  hfjvrun --freq=mesh/freq_h180_w120_f40_tilt<d>.txt --height=1.80 --weight=120
          --abfat=40 --tilt=<d> --tiltlung
  hfjvrun --vfile=mesh/vent_120_tilt<d>.csv --harm=10 --vmin=100 --vmax=400
          (the same body and tilt)
Writes tilt_obese.png here.   python plot_tilt.py
"""
import csv
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
mesh = os.path.join(here, 'mesh')
tilts = [0, 5, 10, 15]
colours = ['#1f3b73', '#2a9d8f', '#e9a03b', '#c8553d']


def tag(t):
    return '' if t == 0 else '_tilt%d' % t


def freq(t):
    L = open(os.path.join(mesh, 'freq_h180_w120_f40%s.txt' % tag(t))).read().split('\n')
    n = int(L[1].split()[1])
    sweep = np.array([[float(v) for v in l.split()] for l in L[2:2 + n]])
    i = 2 + n
    nres = int(L[i].split()[1])
    res = [l.split() for l in L[i + 1:i + 1 + nres]]
    j = i + 1 + nres
    nm = int(L[j].split()[1])
    modes = [l.split() for l in L[j + 1:j + 1 + nm]]
    return sweep, res, modes


def vent(t):
    rows = list(csv.DictReader(open(os.path.join(mesh, 'vent_120%s.csv' % tag(t)))))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0]}


F = {t: freq(t) for t in tilts}
V = {t: vent(t) for t in tilts}

fig, ax = plt.subplots(3, 3, figsize=(16, 13))
fig.suptitle('HFJV, obese torso (1.80 m, 120 kg, 40 % fat), 2 bar, I:E 1:1: head up 0, 5, 10, 15 degrees',
             fontsize=14, y=0.995)

# row 1: ventilation
a = ax[0, 0]
for t, c in zip(tilts, colours):
    a.plot(V[t]['rate_min'], V[t]['rate_min'] * V[t]['VT_mL'] / 1000, color=c, lw=2, label='%d deg' % t)
a.set_title('Minute volume (rate x tidal volume)')
a.set_xlabel('rate, /min'); a.set_ylabel('L/min'); a.legend(title='head up')

a = ax[0, 1]
for t, c in zip(tilts[1:], colours[1:]):
    a.plot(V[t]['rate_min'], 100 * (V[t]['VT_mL'] / V[0]['VT_mL'] - 1), color=c, lw=2, label='%d deg' % t)
a.axhline(0, color='#999999', lw=1, ls='--')
a.set_title('Minute volume: change from supine')
a.set_xlabel('rate, /min'); a.set_ylabel('%'); a.set_ylim(-0.2, 2.2); a.legend(title='head up')

a = ax[0, 2]
for t, c in zip(tilts, colours):
    a.plot(V[t]['rate_min'], V[t]['VT_mL'], color=c, lw=2, label='%d deg, total' % t)
    a.plot(V[t]['rate_min'], V[t]['VTdi_mL'], color=c, lw=2, ls='--')
a.axhline(V[0]['VD_mL'][0], color='#999999', lw=1, ls=':')
a.text(395, V[0]['VD_mL'][0] + 4, 'dead space', ha='right', color='#666666')
a.set_title('Tidal volume (solid) and the diaphragm\'s part (dashed)')
a.set_xlabel('rate, /min'); a.set_ylabel('mL'); a.legend()

# row 2: frequency response (file columns: rate, then R, X of thorax, abdomen, chest wall, respiratory)
def response(a, col, title, ylabel, zero=False):
    for t, c in zip(tilts, colours):
        s = F[t][0]
        k = s[:, 0] >= 60
        a.plot(s[k, 0], s[k, col], color=c, lw=2, label='%d deg' % t)
    if zero:
        a.axhline(0, color='#999999', lw=1, ls='--')
    a.set_title(title); a.set_xlabel('rate, /min'); a.set_ylabel(ylabel); a.legend(title='head up')

response(ax[1, 0], 4, 'Abdomen: reactance', 'cmH2O/(L/s)', True)
response(ax[1, 1], 8, 'Respiratory system below the jet: reactance', 'cmH2O/(L/s)', True)
response(ax[1, 2], 7, 'Respiratory system below the jet: resistance', 'cmH2O/(L/s)')
ax[1, 2].set_ylim(2.4, 3.4)

# row 3: resonance and damping against tilt
def own(t, part, first=True):
    m = [r for r in F[t][1] if r[0] == part and r[1] == 'mode']
    m.sort(key=lambda r: float(r[2]))
    return [float(v) for v in m[0][2:]]          # f_n, f_d, zeta, mL/mm

def crossing(t, part):
    return [float(r[2]) for r in F[t][1] if r[0] == part and r[1] == 'crossing'][0]

def coupled(t):
    # the coupled abdominal mode: the oscillating volume mode nearest 4 Hz
    m = [r for r in F[t][2] if r[0] == 'volume' and float(r[3]) < 0.9]
    m.sort(key=lambda r: abs(float(r[1]) - 4.0))
    return float(m[0][1]), float(m[0][2]), float(m[0][3])

a = ax[2, 0]
a.plot(tilts, [60 * own(t, 'abdomen')[0] for t in tilts], 'o-', color=colours[0], lw=2, label='abdomen alone, f_n')
a.plot(tilts, [60 * own(t, 'abdomen')[1] for t in tilts], 's-', color=colours[1], lw=2, label='abdomen alone, f_d')
a.plot(tilts, [60 * coupled(t)[1] for t in tilts], '^-', color=colours[3], lw=2, label='coupled to the chest, f_d')
a.plot(tilts, [60 * crossing(t, 'abdomen') for t in tilts], 'd--', color=colours[2], lw=2, label='reactance zero')
a.set_title('Abdominal resonance'); a.set_xlabel('head up, degrees'); a.set_ylabel('/min')
a.set_ylim(150, 260); a.set_xticks(tilts); a.legend(ncol=2, fontsize=9)

a = ax[2, 1]
a.plot(tilts, [own(t, 'abdomen')[2] for t in tilts], 'o-', color=colours[0], lw=2, label='abdomen alone')
a.plot(tilts, [coupled(t)[2] for t in tilts], '^-', color=colours[3], lw=2, label='abdomen coupled to the chest')
a.plot(tilts, [own(t, 'thorax')[2] for t in tilts], 's-', color=colours[1], lw=2, label='rib cage alone')
a.set_title('Damping ratio'); a.set_xlabel('head up, degrees'); a.set_ylabel('zeta')
a.set_ylim(0, 0.5); a.set_xticks(tilts); a.legend()

a = ax[2, 2]
a.plot(tilts, [60 * own(t, 'thorax')[0] for t in tilts], 's-', color=colours[1], lw=2, label='rib cage alone, f_n')
a.plot(tilts, [60 * crossing(t, 'respiratory') for t in tilts], 'd--', color=colours[2], lw=2,
       label='respiratory system, reactance zero')
a.set_title('Rib cage and respiratory system resonance'); a.set_xlabel('head up, degrees'); a.set_ylabel('/min')
a.set_ylim(400, 560); a.set_xticks(tilts); a.legend()

for a in ax.flat:
    a.grid(alpha=0.3)
fig.tight_layout()
out = os.path.join(here, 'tilt_obese.png')
fig.savefig(out, dpi=110)
print('Wrote', out)
