"""Ratio of epoch BP/RP spectra in a dimming window to the baseline, vs pseudo-wavelength.
Usage: xp_epoch_ratio.py <epoch_xp.ecsv> <t0_yr> <t1_yr> <out_prefix>"""
import sys, numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
t = Table.read(sys.argv[1], format='ascii.ecsv'); y0, y1, out = float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
res = {}
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
for k, band in enumerate(('bp', 'rp')):
    times, flux, err = [], [], []
    for r in t:
        f = np.asarray(r[f'{band}_flux'], float); e = np.asarray(r[f'{band}_flux_error'], float)
        if f.size < 10 or not np.isfinite(r[f'{band}_obs_time']): continue
        times.append(r[f'{band}_obs_time']); flux.append(f); err.append(e)
    n = min(len(f) for f in flux); flux = np.array([f[:n] for f in flux]); err = np.array([e[:n] for e in err])
    pw = np.asarray(t[0][f'{band}_pseudo_wavelength'], float)[:n]
    yr = Time(np.array(times) + 2455197.5, format='jd').decimalyear
    w = (yr >= y0) & (yr <= y1)
    # use central samples with good signal; integrated flux per transit
    tot = flux.sum(1); base_tot = np.median(tot[~w])
    base = np.median(flux[~w], 0); dip = np.median(flux[w], 0)
    # bootstrap error on the ratio from baseline transit-to-transit scatter
    rng = np.random.default_rng(0); bs = []
    for _ in range(500):
        bi = rng.choice(np.where(~w)[0], (~w).sum()); di = rng.choice(np.where(w)[0], w.sum())
        bs.append(np.median(flux[di], 0) / np.median(flux[bi], 0))
    ratio, rerr = dip / base, np.std(bs, 0)
    good = base > 0.15 * base.max()
    res[band] = dict(n_in=int(w.sum()), n_out=int((~w).sum()), integrated_ratio=float(np.median(tot[w]) / base_tot),
                     ratio_mean=float(np.average(ratio[good], weights=1 / rerr[good] ** 2)))
    # blue half vs red half of each band
    gi = np.where(good)[0]; h = len(gi) // 2
    res[band]['blue_half'] = float(np.median(ratio[gi[:h]])); res[band]['red_half'] = float(np.median(ratio[gi[h:]]))
    ax[k].errorbar(pw[good], ratio[good], rerr[good], fmt='o', ms=3, color='b' if band == 'bp' else 'r')
    ax[k].axhline(1, color='k', lw=.5); ax[k].set(xlabel=f'{band.upper()} pseudo-wavelength (blue -> red)', ylabel='dip / baseline', ylim=(0.3, 1.3),
              title=f'{band.upper()}: {w.sum()} dimmed vs {(~w).sum()} baseline transits')
    # per-transit integrated flux time series for the record
    pd.DataFrame({'yr': yr, 'rel_integrated': tot / base_tot}).to_csv(f'{out}_{band}_integrated.csv', index=False)
fig.tight_layout(); fig.savefig(f'{out}.png', dpi=110)
for b, v in res.items(): print(b, {k: round(x, 3) if isinstance(x, float) else x for k, x in v.items()})
