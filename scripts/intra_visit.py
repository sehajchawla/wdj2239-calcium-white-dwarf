"""Do depths change between the two field-of-view transits of one Gaia visit (~106 min apart)?
Compares pair differences inside the dimming window with baseline pairs, in units of their errors.
Usage: intra_visit.py <source_id> <t0_yr> <t1_yr>"""
import sys, numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
sid, y0, y1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
t = t[np.isfinite(t.g_flux) & (t.g_flux > 0) & (t.g_n_obs >= 5)].sort_values('g_obs_time')
med = np.median(t.g_flux); t['rel'] = t.g_flux / med; t['err'] = t.g_flux_error / med
t['yr'] = Time(t.g_obs_time + 2455197.5, format='jd').decimalyear
rows = []
tt = t.reset_index(drop=True)
for i in range(len(tt) - 1):
    dt_h = (tt.g_obs_time[i + 1] - tt.g_obs_time[i]) * 24
    if dt_h < 8:     # same visit: FOV pair (1.77 h) or consecutive spin (6 h)
        a, b = tt.loc[i], tt.loc[i + 1]
        rows.append(dict(yr=a.yr, dt_h=dt_h, rel1=a.rel, rel2=b.rel, diff=b.rel - a.rel,
                         z=(b.rel - a.rel) / np.hypot(a.err, b.err), dip=(y0 <= a.yr <= y1)))
p = pd.DataFrame(rows)
print(p.round(3).to_string())
base = p[~p.dip]; dip = p[p.dip]
print(f'\nbaseline pairs: n={len(base)}, rms z = {np.sqrt(np.mean(base.z**2)):.2f}, rms diff = {np.sqrt(np.mean(base["diff"]**2)):.3f}')
print(f'dip pairs:      n={len(dip)}, rms z = {np.sqrt(np.mean(dip.z**2)):.2f}, rms diff = {np.sqrt(np.mean(dip["diff"]**2)):.3f}')
# chi2 of dip pair differences, normalised by the baseline rms z (empirical error scaling)
s = np.sqrt(np.mean(base.z**2)); chi2 = np.sum((dip.z / s)**2)
from scipy.stats import chi2 as C
print(f'chi2(dip, scaled) = {chi2:.1f} for {len(dip)} pairs, p = {C.sf(chi2, len(dip)):.3g}')
p.to_csv(f'analysis/intra_visit_{sid}.csv', index=False)
