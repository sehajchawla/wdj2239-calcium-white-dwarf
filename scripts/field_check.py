"""Systematics test: do field stars observed in the same Gaia transits also dim during the
candidate's dimming window? Usage: field_check.py <candidate_id> <field_ids.csv> <t0_yr> <t1_yr>"""
import sys, os, numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

cid, fcsv, y0, y1 = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), float(sys.argv[4])

def load(sid):
    t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    t = t[np.isfinite(t.g_flux) & (t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
    t['rel'] = t.g_flux / np.median(t.g_flux)
    t['yr'] = Time(t.g_obs_time + 2455197.5, format='jd').decimalyear
    return t

c = load(cid)
inw = lambda t: (t.yr >= y0) & (t.yr <= y1)
rows = [dict(source_id=cid, role='candidate', n=len(c), n_in=int(inw(c).sum()),
             med_in=c.rel[inw(c)].median(), med_out=c.rel[~inw(c)].median(), n_shared=len(c))]
fig, ax = plt.subplots(figsize=(9, 4))
ax.plot(c.yr, c.rel, 'o', color='crimson', label=f'candidate {cid}', zorder=5)
for sid in pd.read_csv(fcsv).source_id:
    if not os.path.exists(f'data/lc/{sid}.ecsv'): continue
    f = load(sid)
    # transits shared with the candidate (same field-of-view pass: times within ~1 min)
    m = pd.merge_asof(c[['g_obs_time']].sort_values('g_obs_time'), f[['g_obs_time', 'rel', 'yr']].sort_values('g_obs_time'),
                      on='g_obs_time', direction='nearest', tolerance=0.001).dropna()
    rows.append(dict(source_id=sid, role='field', n=len(f), n_in=int(inw(f).sum()),
                     med_in=f.rel[inw(f)].median(), med_out=f.rel[~inw(f)].median(), n_shared=len(m),
                     shared_in_med=m.rel[(m.yr >= y0) & (m.yr <= y1)].median()))
    ax.plot(f.yr, f.rel, '.', ms=4, alpha=.5)
ax.axvspan(y0, y1, color='grey', alpha=.15)
ax.set(xlabel='year', ylabel='relative G flux', ylim=(0.4, 1.4), title='Candidate vs field stars, same Gaia transits')
ax.legend(loc='lower right'); fig.tight_layout(); fig.savefig(f'plots/field_check_{cid}.png', dpi=110)
print(pd.DataFrame(rows).round(3).to_string())
