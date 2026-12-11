"""Scan-angle test: do a candidate's dimmed transits occur at particular scan position angles?
A hidden neighbour entering/leaving the window would make flux depend on scan angle.
Usage: scan_angle.py <source_id> [thresh]"""
import sys, numpy as np, pandas as pd
from astropy.table import Table
sid = int(sys.argv[1]); thr = float(sys.argv[2]) if len(sys.argv) > 2 else 0.85
p = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
p = p[(p.g_n_obs >= 5) & (p.g_flux > 0)].copy(); p['rel'] = p.g_flux / p.g_flux.median()
ta = Table.read(f'data/epoch_astrometry/{sid}.ecsv', format='ascii.ecsv')
# scan_pos_angle is stored per CCD (array per transit, degrees): take the transit mean
a = pd.DataFrame({'transit_id': np.array(ta['transit_id']),
                  'scan_pos_angle': [float(np.nanmean(np.asarray(v, float))) for v in ta['scan_pos_angle']]})
m = p.merge(a, on='transit_id', how='left')
if m.scan_pos_angle.isna().mean() > 0.5:   # transit_id schemes differ: match on time instead
    a2 = Table.read(f'data/epoch_astrometry/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    print('transit_id match failed; columns:', a2.columns.tolist()[:6]); sys.exit()
ang = m.scan_pos_angle % 180
m['ang'] = ang; dip = m.rel < thr
print(f'{sid}: {len(m)} transits, {dip.sum()} dimmed (<{thr}), matched angles {m.ang.notna().sum()}')
print('dimmed transits:'); print(m[dip][['g_obs_time', 'rel', 'ang']].round(3).to_string(index=False))
# for each dimmed transit: undimmed transits at scan angle within 10 deg
for _, r in m[dip].iterrows():
    d = np.abs(((m.ang - r.ang) + 90) % 180 - 90); near = m[(~dip) & (d < 10)]
    print(f'  angle {r.ang:6.1f}: {len(near)} undimmed transits within 10 deg, median rel {near.rel.median():.3f}')
# harmonic fit of rel vs 2*angle (180-deg symmetric), as Gaia's phot_g_harmonic_amplitude
X = np.c_[np.ones(len(m)), np.cos(np.radians(2 * m.ang)), np.sin(np.radians(2 * m.ang))]
ok = m.ang.notna() & ~dip
c = np.linalg.lstsq(X[ok], m.rel[ok], rcond=None)[0]
print(f'harmonic amplitude of undimmed transits vs scan angle: {np.hypot(c[1], c[2]):.4f}')
