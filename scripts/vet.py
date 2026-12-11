"""Per-light-curve dip vetting on Gaia DR4 epoch photometry.

For each candidate: clean the G light curve (drop flagged / rejected transits),
count significant faint outliers, check that dips are also seen in BP and RP
(real dimming is achromatic or dust-reddened; a spurious G-only point is suspect),
and run a Box Least Squares search for a period. Writes data/vetted.csv and plots.
"""
import glob, os, numpy as np, pandas as pd
from astropy.table import Table
from astropy.timeseries import BoxLeastSquares
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

os.makedirs('plots', exist_ok=True)
cand = pd.read_parquet('data/wd_sample.parquet').set_index('source_id')

def load(sid):
    t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    # drop transits where few CCDs contributed: partial/truncated windows give spurious faint points
    t = t[np.isfinite(t.g_flux) & (t.g_flux > 0) & (t.g_n_obs >= 5)]
    return t

CACHE = 'data/vet_cache.csv'   # per-source results, so reruns only process new light curves
done = pd.read_csv(CACHE) if os.path.exists(CACHE) else pd.DataFrame(columns=['source_id'])
rows = done.to_dict('records'); seen = set(done.source_id.astype('int64'))
for f in sorted(glob.glob('data/lc/[0-9]*.ecsv')):
    sid = int(os.path.basename(f).split('.')[0])
    if sid not in cand.index or sid in seen: continue
    t = load(sid)
    if len(t) < 20: continue
    med = np.median(t.g_flux); rel = t.g_flux / med
    sig = 1.4826 * np.median(np.abs(rel - 1))
    err = np.maximum(t.g_flux_error / med, sig)
    z = (rel - 1) / err
    dips = z < -5; bumps = z > 5
    # colour check: for dip epochs, is BP and RP also faint?
    bpm, rpm = np.nanmedian(t.bp_flux), np.nanmedian(t.rp_flux)
    bp_rel, rp_rel = t.bp_flux / bpm, t.rp_flux / rpm
    bp_conf = np.nanmedian(bp_rel[dips]) if dips.any() else np.nan
    rp_conf = np.nanmedian(rp_rel[dips]) if dips.any() else np.nan
    # BLS period search, 0.05-20 d, durations sized for WD eclipses/transits
    tt = t.g_obs_time.values; y = rel.values
    bls = BoxLeastSquares(tt, y, dy=err.values)
    periods = np.exp(np.linspace(np.log(0.05), np.log(20), 60000))
    res = bls.power(periods, [0.004, 0.01, 0.02, 0.04], objective='snr')
    k = np.argmax(res.power)
    p_best, snr = res.period[k], res.power[k]
    rows.append(dict(source_id=sid, n=len(t), sigma=sig, n_dip5=int(dips.sum()), n_bump5=int(bumps.sum()),
                     min_rel=y.min(), bp_in_dip=bp_conf, rp_in_dip=rp_conf, bls_period=p_best,
                     bls_snr=snr, bls_depth=res.depth[k], baseline=tt.max() - tt.min()))
    # plot
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.2))
    ax[0].errorbar(tt, y, err, fmt='.', ms=3, color='k', alpha=.7, lw=.5)
    ax[0].plot(tt[dips], y[dips], 'o', mfc='none', mec='r')
    ax[0].plot(t.bp_obs_time, bp_rel, '.', ms=2, color='b', alpha=.4)
    ax[0].plot(t.rp_obs_time, rp_rel, '.', ms=2, color='r', alpha=.4)
    ax[0].set(xlabel='BJD-2455197.5 [d]', ylabel='rel. flux', title=f'{sid}  G={cand.loc[sid].phot_g_mean_mag:.2f}')
    ph = ((tt - res.transit_time[k]) / p_best + 0.5) % 1 - 0.5
    ax[1].plot(ph, y, '.', color='k', ms=3); ax[1].set(xlabel=f'phase (P={p_best:.5f} d, snr={snr:.1f})')
    fig.tight_layout(); fig.savefig(f'plots/{sid}.png', dpi=90); plt.close(fig)

pd.DataFrame(rows).to_csv(CACHE, index=False)
v = pd.DataFrame(rows).set_index('source_id').join(cand)
# Real occultations dim BP and RP too; G-only dips are processing artefacts
v['achromatic_ok'] = (v.bp_in_dip < 0.9) | (v.rp_in_dip < 0.9)
v['verdict'] = np.where(v.n_dip5 == 0, 'no-dips', np.where(v.achromatic_ok, 'REAL-candidate', 'G-only-artefact'))
v.to_csv('data/vetted.csv')
print(v.sort_values('n_dip5', ascending=False)[['phot_g_mean_mag', 'bp_rp', 'abs_g', 'n', 'n_dip5', 'n_bump5', 'min_rel',
      'bp_in_dip', 'rp_in_dip', 'bls_period', 'bls_snr', 'phot_variable_best_class', 'verdict']].head(60).to_string())
