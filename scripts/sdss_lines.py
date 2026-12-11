"""Equivalent widths of key lines in the SDSS-V BOSS spectrum of candidate 1.
Continuum: linear fit to two side bands per line. EW = sum(1 - f/c) dlam over the line window,
error from the pipeline inverse variance (continuum error ignored, so errors are lower limits).
Writes data/sdss/c1_ew.csv. Usage: python3 scripts/sdss_lines.py"""
import numpy as np, pandas as pd
from astropy.io import fits

h = fits.open('data/sdss/c1_spec_59897.fits')
d = h[1].data
lam = 10 ** d['LOGLAM']; f = d['FLUX'].astype(float); iv = d['IVAR'].astype(float)
ok = (iv > 0) & (d['AND_MASK'] == 0)
lam_vac = lam  # BOSS wavelengths are vacuum

# name, rest vacuum wavelength, line half-width (A), blue band, red band
LINES = [
    ('Ca II K', 3934.78, 8, (3905, 3925), (3945, 3960)),
    ('Ca II H', 3969.59, 7, (3945, 3960), (3980, 3995)),
    ('He I 4471', 4472.73, 10, (4420, 4455), (4490, 4520)),
    ('Mg II 4481', 4482.38, 5, (4420, 4455), (4490, 4520)),
    ('He I 5876', 5877.25, 12, (5820, 5860), (5900, 5940)),
    ('H alpha', 6564.61, 15, (6500, 6540), (6590, 6630)),
    ('H beta', 4862.68, 15, (4800, 4835), (4890, 4925)),
    ('Na D (ISM)', 5891.58, 6, (5860, 5880), (5905, 5925)),
]

def ew(name, l0, hw, b, r, dv=0.0):
    lc = l0 * (1 + dv / 2.998e5)
    sb = ok & (((lam > b[0]) & (lam < b[1])) | ((lam > r[0]) & (lam < r[1])))
    p = np.polyfit(lam[sb], f[sb], 1, w=np.sqrt(iv[sb]))
    c = np.polyval(p, lam)
    m = ok & (np.abs(lam - lc) < hw)
    dl = np.gradient(lam)[m]
    val = np.sum((1 - f[m] / c[m]) * dl)
    err = np.sqrt(np.sum((dl / c[m]) ** 2 / iv[m]))
    return val, err

if __name__ == '__main__':
    rows = []
    for name, l0, hw, b, r in LINES:
        v, e = ew(name, l0, hw, b, r)
        rows.append(dict(line=name, rest_vac=l0, ew_A=round(v, 2), err_A=round(e, 2), sig=round(v / e, 1)))
    # Ca II K centroid velocity: minimise flux-weighted absorption within +-300 km/s
    m = ok & (np.abs(lam - 3934.78) < 6)
    b = ok & (((lam > 3905) & (lam < 3925)) | ((lam > 3945) & (lam < 3960)))
    c = np.polyval(np.polyfit(lam[b], f[b], 1), lam)
    depth = np.clip(1 - f[m] / c[m], 0, None)
    vk = (np.sum(lam[m] * depth) / np.sum(depth) / 3934.78 - 1) * 2.998e5
    out = pd.DataFrame(rows)
    print(out.to_string(index=False))
    print(f'Ca II K absorption-weighted centroid velocity: {vk:+.0f} km/s')
    print('SDSS pipeline:', h[2].data['CLASS'][0], h[2].data['SUBCLASS'][0],
          'S/N median', round(float(h[2].data['SN_MEDIAN_ALL'][0]), 1))
    out.to_csv('data/sdss/c1_ew.csv', index=False)
