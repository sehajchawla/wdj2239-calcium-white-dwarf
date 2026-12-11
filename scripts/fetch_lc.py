"""Fetch Gaia DR4 epoch photometry (ECSV) for a list of source_ids. Usage: fetch_lc.py ids.csv [n]"""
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
                open(out, 'w').write(r.text); return sid, 'ok'
            err = f'{r.status_code} {r.text[:100]!r}'
        except Exception as e: err = repr(e)
        time.sleep(5 * (a + 1))
    return sid, f'FAIL {err}'

if __name__ == '__main__':
    ids = pd.read_csv(sys.argv[1]).source_id.astype('int64').tolist()
    if len(sys.argv) > 2: ids = ids[:int(sys.argv[2])]
    with cf.ThreadPoolExecutor(1) as ex:
        for i, (sid, st) in enumerate(ex.map(get, ids)):
            if st != 'cached': print(i, sid, st, flush=True)
