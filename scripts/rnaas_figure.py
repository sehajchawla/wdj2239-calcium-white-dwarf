"""Single RNAAS figure for Gaia DR4 2212797391765189760 (WDJ223900.68+665500.58).
(a) 2010-2026 light curve: Pan-STARRS, Gaia DR4 G, ZTF, each normalised to its own median.
(b) Gaia 2014.6-2016.6 zoom: G, BP, RP of the white dwarf and the median of 12 field stars in
    the same transits.
(c) SDSS-V BOSS spectrum around Ca II H&K and He I 4471.
Usage: python3 scripts/rnaas_figure.py  ->  plots/rnaas_fig1.png / .pdf"""
import numpy as np, pandas as pd
from astropy.table import Table
from astropy.time import Time
from astropy.io import fits
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

CID = 2212797391765189760
BLUE, ORANGE, AQUA, GREY = '#257de0', '#f47230', '#00b894', '#8a8a8a'
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': '#555555', 'xtick.color': '#333333', 'ytick.color': '#333333'})

def gaia(sid):
    t = Table.read(f'data/lc/{sid}.ecsv', format='ascii.ecsv').to_pandas()
    t = t[np.isfinite(t.g_flux) & (t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
    t['yr'] = Time(t.g_obs_time + 2455197.5, format='jd').decimalyear
    for b in 'g', 'bp', 'rp':
        t[f'{b}_rel'] = t[f'{b}_flux'] / np.nanmedian(t[f'{b}_flux'])
        t[f'{b}_erel'] = t[f'{b}_flux_error'] / np.nanmedian(t[f'{b}_flux'])
    return t

c = gaia(CID)
# field-star median relative flux in each of the candidate's transits
fids = pd.concat([pd.read_csv('data/field_c1.csv'), pd.read_csv('data/field_c1_blue.csv')]).source_id
per = []
for sid in fids:
    try: f = gaia(sid)
    except FileNotFoundError: continue
    m = pd.merge_asof(c[['g_obs_time']].sort_values('g_obs_time'), f[['g_obs_time', 'g_rel']].sort_values('g_obs_time'),
                      on='g_obs_time', direction='nearest', tolerance=0.001)
    per.append(m.set_index('g_obs_time').g_rel.rename(sid))
field = pd.concat(per, axis=1)
fmed = field.median(axis=1); fn = field.notna().sum(axis=1)
fyr = Time(fmed.index.values + 2455197.5, format='jd').decimalyear

# Pan-STARRS (g,r,i; drop exposures with the anomalous infoFlag 35651585 pattern? keep all, normalise per band)
ps = pd.read_csv('data/ps1/c1_detections.csv'); ps = ps[ps.psfFlux > 0].copy()
ps['rel'] = ps.groupby('filterID').psfFlux.transform(lambda x: x / x.median())
ps['yr'] = Time(ps.obsTime, format='mjd').decimalyear
ps = ps[ps.filterID.isin([1, 2, 3, 4])]
# ZTF nightly medians, per band, clean points only
z = pd.read_csv(f'data/ztf/{CID}.csv'); z = z[(z.catflags == 0) & (z.filtercode.isin(['zg', 'zr']))].copy()
z['flux'] = 10 ** (-0.4 * z.mag); z['night'] = np.floor(z.mjd)
zn = z.groupby(['filtercode', 'night']).flux.median().reset_index()
zn['rel'] = zn.groupby('filtercode').flux.transform(lambda x: x / x.median())
zn['yr'] = Time(zn.night, format='mjd').decimalyear

fig = plt.figure(figsize=(7.0, 6.4))
gs = fig.add_gridspec(3, 1, height_ratios=[1, 1.15, 1.1], hspace=0.42)
ax = fig.add_subplot(gs[0])
ax.plot(ps.yr, ps.rel, 's', ms=3, color=ORANGE, alpha=.8, label='Pan-STARRS g,r,i,z')
ax.plot(c.yr, c.g_rel, 'o', ms=3.5, color=BLUE, label='Gaia DR4 G')
ax.plot(zn.yr, zn.rel, 'D', ms=2, color=AQUA, alpha=.45, label='ZTF g,r (nightly)')
ax.axvspan(2015.20, 2015.85, color=GREY, alpha=.15, lw=0)
ax.set(ylim=(0.45, 1.4), xlim=(2010.2, 2026.0), ylabel='relative flux')
ax.legend(loc='lower right', ncol=3, frameon=False, fontsize=7.5)
ax.text(0.005, 0.95, '(a)', transform=ax.transAxes, va='top', fontweight='bold')

ax = fig.add_subplot(gs[1])
w = (c.yr > 2014.6) & (c.yr < 2016.6)
fw = (fyr > 2014.6) & (fyr < 2016.6) & (fn.values >= 3)
ax.plot(fyr[fw], fmed.values[fw], '_', ms=10, mew=2, color=GREY, label='12 field stars, same transits (median)')
ax.errorbar(c.yr[w] - 0.004, c.bp_rel[w], c.bp_erel[w], fmt='^', ms=3.5, color=AQUA, lw=.8, label='Gaia BP')
ax.errorbar(c.yr[w] + 0.004, c.rp_rel[w], c.rp_erel[w], fmt='v', ms=3.5, color=ORANGE, lw=.8, label='Gaia RP')
ax.errorbar(c.yr[w], c.g_rel[w], c.g_erel[w], fmt='o', ms=4, color=BLUE, lw=.8, label='Gaia G')
ax.axhline(1, color='#bbbbbb', lw=.8, zorder=0)
ax.set(ylim=(0.35, 1.75), xlim=(2014.6, 2016.6), ylabel='relative flux', xlabel='year')
ax.legend(loc='upper center', ncol=4, frameon=False, fontsize=7.2, handletextpad=0.3, columnspacing=1.0)
ax.text(0.005, 0.95, '(b)', transform=ax.transAxes, va='top', fontweight='bold')

ax = fig.add_subplot(gs[2])
d = fits.open('data/sdss/c1_spec_59897.fits')[1].data
lam = 10 ** d['LOGLAM']; fl = d['FLUX'].astype(float); iv = d['IVAR']
m = (lam > 3850) & (lam < 4560) & (iv > 0)
k = np.ones(3) / 3
ax.plot(lam[m], fl[m], color='#c8c8c8', lw=.6, drawstyle='steps-mid')
ax.plot(lam[m], np.convolve(fl[m], k, mode='same'), color=BLUE, lw=1.1)
for l0, lab in [(3934.78, 'Ca II K'), (3969.59, 'Ca II H'), (4472.73, 'He I'), (4027.3, 'He I'), (4389.2, 'He I')]:
    ax.axvline(l0, color='#555555', lw=.6, ls=':')
    ax.text(l0 + 3, 25.5, lab, fontsize=7, color='#333333', rotation=90, va='top')
ax.set(xlim=(3850, 4560), ylim=(0, 26), xlabel=r'vacuum wavelength ($\AA$)', ylabel=r'$F_\lambda$ ($10^{-17}$ cgs)')
ax.text(0.005, 0.95, '(c)', transform=ax.transAxes, va='top', fontweight='bold')
fig.savefig('figures/rnaas_fig1.png', dpi=200, bbox_inches='tight')
fig.savefig('figures/rnaas_fig1.pdf', bbox_inches='tight')
print('field stars used:', field.shape[1], ' transits with >=3 field stars:', int((fn >= 3).sum()))
