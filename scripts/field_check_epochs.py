"""Systematics test for episodic dippers: at the candidate's own dip transits, are field stars
(same Gaia transits) also faint? Usage: field_check_epochs.py <candidate_id> <field_ids.csv> [thresh]"""
import sys, os, numpy as np, pandas as pd
from astropy.table import Table

cid, fcsv = int(sys.argv[1]), sys.argv[2]
thr = float(sys.argv[3]) if len(sys.argv) > 3 else 0.85

def load(sid):
    t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    t = t[np.isfinite(t.g_flux) & (t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
    t['rel'] = t.g_flux / np.median(t.g_flux)
    return t[['g_obs_time', 'rel']].sort_values('g_obs_time')

c = load(cid)
dips = c[c.rel < thr]
print(f'candidate {cid}: {len(c)} transits, {len(dips)} with rel < {thr}: median {dips.rel.median():.3f}')
rows = []
for sid in pd.read_csv(fcsv).source_id:
    if not os.path.exists(f'data/lc/{sid}.ecsv'): continue
    f = load(sid)
    sig = 1.4826 * np.median(np.abs(f.rel - 1))
    m = pd.merge_asof(dips[['g_obs_time']], f, on='g_obs_time', direction='nearest', tolerance=0.001).dropna()
    rows.append(dict(source_id=sid, field_sigma=round(sig, 3), shared_dip_transits=len(m),
                     median_rel_at_dips=round(m.rel.median(), 3) if len(m) else np.nan,
                     min_rel_at_dips=round(m.rel.min(), 3) if len(m) else np.nan))
r = pd.DataFrame(rows); print(r.to_string())
r.to_csv(f'data/field_check_epochs_{cid}.csv', index=False)
