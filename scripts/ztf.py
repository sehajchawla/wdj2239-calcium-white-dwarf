"""Fetch ZTF light curves from IRSA for candidates (dec > -30 only) and look for dips.
Usage: ztf.py candidates.csv"""
import sys, os, io, time, requests, numpy as np, pandas as pd, concurrent.futures as cf
URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
os.makedirs('data/ztf', exist_ok=True)

def get(row):
    sid, ra, dec = int(row.source_id), row.ra, row.dec
    out = f'data/ztf/{sid}.csv'
    if not os.path.exists(out):
        for a in range(3):
            try:
                r = requests.get(URL, params=dict(POS=f'CIRCLE {ra} {dec} 0.0005', BANDNAME='g,r',
                                                  FORMAT='csv', BAD_CATFLAGS_MASK=32768), timeout=300)
                if r.ok: open(out, 'w').write(r.text); break
            except Exception: time.sleep(5)
        else: return sid, None
    lc = pd.read_csv(out)
    if len(lc) == 0: return sid, dict(ztf_n=0)
    res = dict(ztf_n=len(lc))
    for band in ('zg', 'zr'):
        b = lc[(lc.filtercode == band) & (lc.catflags == 0)]
        # ZTF returns one object per field/ccd/filter: normalise each separately
        b = b.assign(rel=b.groupby('oid').mag.transform(lambda m: m - m.median()))
        if len(b) < 20: continue
        sig = 1.4826 * np.median(np.abs(b.rel))
        z = b.rel / np.hypot(b.magerr, sig)
        res[f'{band}_n'] = len(b); res[f'{band}_sig'] = sig
        res[f'{band}_ndip5'] = int((z > 5).sum())       # fainter = larger mag
        res[f'{band}_nbright5'] = int((z < -5).sum())
        res[f'{band}_maxdip'] = b.rel.max()
    return sid, res

if __name__ == '__main__':
    c = pd.read_csv(sys.argv[1])
    c = c[c.dec > -30]
    with cf.ThreadPoolExecutor(4) as ex:
        out = {sid: r for sid, r in ex.map(get, [r for _, r in c.iterrows()]) if r is not None}
    z = pd.DataFrame.from_dict(out, orient='index'); z.index.name = 'source_id'
    z.to_csv('data/ztf_summary.csv'); print(z.to_string())
