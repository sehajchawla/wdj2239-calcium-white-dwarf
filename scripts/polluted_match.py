"""Match SDSS-V DR19 SnowWhite white dwarf classifications to our Gaia DR4 WD sample and compare
dimming statistics of metal-polluted vs other white dwarfs.
Usage: python3 scripts/polluted_match.py <astraAllStarSnowWhite-0.6.0.fits.gz>"""
import sys, numpy as np, pandas as pd
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

sw = fits.open(sys.argv[1])[1].data
cl = np.array([str(c) for c in sw['classification']])
N = lambda a: np.asarray(a).astype(np.asarray(a).dtype.newbyteorder('='))
d = pd.DataFrame({'sdss_id': N(sw['sdss_id']), 'dr3': N(sw['gaia_dr3_source_id']), 'ra': N(sw['ra']), 'dec': N(sw['dec']),
                  'cls': cl, 'snr': N(sw['snr'])})
pcols = [c for c in sw.columns.names if c.startswith('p_')]
metal_p = [c for c in pcols if 'z' in c[2:]]          # p_daz, p_dbz, p_dz, ... (any class with metals)
d['p_metal'] = np.sum([N(sw[c]) for c in metal_p], axis=0)
d['metal'] = np.array(['Z' in c for c in cl])
d = d.sort_values('snr', ascending=False).drop_duplicates('sdss_id')

s = pd.read_parquet('data/wd_sample.parquet')
# match by position (DR3 and DR4 source_ids are usually but not always identical)
cs = SkyCoord(s.ra.values * u.deg, s.dec.values * u.deg)
cd = SkyCoord(d.ra.values * u.deg, d.dec.values * u.deg)
idx, sep, _ = cd.match_to_catalog_sky(cs)
d['sep'] = sep.arcsec; d['row'] = idx
m = d[d.sep < 1.5].copy()
m = m.join(s.reset_index(drop=True), on='row', rsuffix='_g')
print(f'SnowWhite unique: {len(d)}, matched to DR4 sample: {len(m)}, metal-class matched: {m.metal.sum()}')
m.to_csv('analysis/snowwhite_x_dr4.csv', index=False)

for lab, g in [('metal (class has Z)', m[m.metal]), ('other', m[~m.metal])]:
    c = g[g.clean]
    print(f'\n{lab}: n={len(g)}, clean={len(c)}')
    for col in ['phot_g_flux_skewness', 'dip_sig', 'asym', 'min_asym']:
        print(f'  {col:22s} median {c[col].median():7.2f}   frac<-1 skew' if col == 'phot_g_flux_skewness' else f'  {col:22s} median {c[col].median():7.2f}', end='')
        print(f'  ({(c[col] < -1).mean():.3f})' if col == 'phot_g_flux_skewness' else '')
    print('  in our selection (selA|selB):', int((c.selA | c.selB).sum()))
