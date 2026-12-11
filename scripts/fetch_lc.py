"""Fetch Gaia DR4 epoch photometry (ECSV) for a list of source_ids.
Usage: fetch_lc.py ids.csv [n] [workers]  (workers default 1)"""
import sys, os, time, requests, pandas as pd, concurrent.futures as cf
URL = ("https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID={}"
       "&RELEASE=Gaia+DR4&FORMAT=ecsv&DATA_STRUCTURE=DATAMODEL_STANDARD&VALID_DATA=false")
os.makedirs('data/lc', exist_ok=True)

def get(sid):
    out = f'data/lc/{sid}.ecsv'
    if os.path.exists(out) and os.path.getsize(out) > 1000: return sid, 'cached'
    for a in range(8):
        try:
            r = requests.get(URL.format(sid), timeout=280)
            if r.ok and r.text.startswith('# %ECSV'):
                tmp = out + '.part'; open(tmp, 'w').write(r.text); os.replace(tmp, out); return sid, 'ok'
            err = f'{r.status_code} {r.text[:100]!r}'
        except Exception as e: err = repr(e)
        time.sleep(5 * (a + 1))
    return sid, f'FAIL {err}'

if __name__ == '__main__':
    ids = pd.read_csv(sys.argv[1]).source_id.astype('int64').tolist()
    if len(sys.argv) > 2 and int(sys.argv[2]) > 0: ids = ids[:int(sys.argv[2])]
    nw = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    ids = [i for i in ids if not (os.path.exists(f'data/lc/{i}.ecsv') and os.path.getsize(f'data/lc/{i}.ecsv') > 1000)]
    print('to fetch', len(ids), 'workers', nw, flush=True)
    with cf.ThreadPoolExecutor(nw) as ex:
        for i, (sid, st) in enumerate(ex.map(get, ids)):
            if st != 'cached': print(i, sid, st, flush=True)
