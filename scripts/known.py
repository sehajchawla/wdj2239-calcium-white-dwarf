"""Check candidates against VizieR: VSX (known variables), Gentile Fusillo+2021 WD catalogue,
Ritter&Kolb CVs. Usage: known.py candidates.csv"""
import sys, io, time, requests, pandas as pd, concurrent.futures as cf
VZ = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
CATS = {'vsx': ('B/vsx/vsx', 'Name,Type,Period,max,min', 5),
        'gf21': ('J/MNRAS/508/3877/maincat', 'WDJname,Pwd,TeffH,loggH', 3),
        'rkcv': ('B/cb/cbdata', 'Name,Type1,Orb.Per', 5)}

def cone(ra, dec, cat, cols, r):
    p = {'-source': cat, '-c': f'{ra:.6f} {dec:+.6f}', '-c.rs': r, '-out': cols, '-out.max': 3, '-out.add': '_r', '-sort': '_r'}
    for _ in range(3):
        try:
            t = requests.get(VZ, params=p, timeout=60).text
            if t.lstrip().startswith('<'): raise IOError('html')
            lines = [l for l in t.splitlines() if l.strip() and not l.startswith('#')]
            # layout: header, units, dashes, data...
            if len(lines) <= 3: return None
            d = pd.read_csv(io.StringIO('\n'.join([lines[0]] + lines[3:])), sep='\t')
            return {k.strip(): (v.strip() if isinstance(v, str) else v) for k, v in d.iloc[0].to_dict().items()}
        except Exception: time.sleep(3)
    return 'ERR'

def one(row):
    out = {'source_id': row.source_id}
    for k, (cat, cols, r) in CATS.items():
        m = cone(row.ra, row.dec, cat, cols, r)
        if isinstance(m, dict):
            for c, v in m.items(): out[f'{k}_{c.strip()}'] = v
        out[f'in_{k}'] = isinstance(m, dict)
    return out

if __name__ == '__main__':
    c = pd.read_csv(sys.argv[1])
    with cf.ThreadPoolExecutor(4) as ex:
        res = pd.DataFrame(list(ex.map(one, [r for _, r in c.iterrows()])))
    res.to_csv(sys.argv[1].replace('.csv', '_known.csv'), index=False)
    print(res[[c for c in res.columns if c.startswith('in_') or c in ('source_id', 'vsx_Name', 'vsx_Type', 'gf21_Pwd')]].to_string())
