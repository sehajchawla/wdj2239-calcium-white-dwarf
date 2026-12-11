"""Which orbital periods are excluded for a recurring 2015-like event, given all observations?
An event of duration D (yr) centred at the 2015 event's mid-time recurs every P years; it is
'excluded' if any non-2015 epoch falls inside a recurrence window. Phase is fixed by the 2015 event.
Usage: recurrence_limit.py"""
import numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
C = 2212797391765189760
g = Table.read(f'data/lc/{C}.ecsv', format='ascii.ecsv').to_pandas()
g = g[np.isfinite(g.g_flux) & (g.g_n_obs >= 5)]
gy = Time(g.g_obs_time + 2455197.5, format='jd').decimalyear
ps = pd.read_csv('data/ps1/c1_detections.csv'); py = Time(ps.obsTime, format='mjd').decimalyear
z = pd.read_csv(f'data/ztf/{C}.csv'); z = z[z.catflags == 0]
zy = np.unique(Time(np.floor(z.mjd), format='mjd').decimalyear)
t_mid, D_obs = (2015.27 + 2015.78) / 2, 2015.89 - 2015.17      # event mid-time and full duration incl. ingress/egress
epochs = np.concatenate([gy[(gy < 2015.05) | (gy > 2015.95)], py, zy])
print(f'epochs used: Gaia {np.sum((gy<2015.05)|(gy>2015.95))}, PS1 {len(py)}, ZTF nights {len(zy)}; span {epochs.min():.1f}-{epochs.max():.1f}')
P = np.arange(0.8, 40, 0.01)
for D in [0.5, D_obs]:
    hit = np.array([np.any(np.abs(((epochs - t_mid + p / 2) % p) - p / 2) < D / 2) for p in P])
    allowed = P[~hit]
    print(f'duration {D:.2f} yr: smallest allowed period {allowed.min():.2f} yr; allowed below 10 yr: {np.sum(allowed<10)} of {np.sum(P<10)} trial periods'
          + (f' (e.g. {", ".join(f"{a:.2f}" for a in allowed[allowed<10][:8])})' if np.any(allowed<10) else ''))
