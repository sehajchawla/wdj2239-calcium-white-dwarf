"""Empirical Ca II K equivalent width -> log(Ca/He) calibration for He-rich polluted WDs.
Calibrators: Coutu et al. (2019, ApJ 885, 74) DBZ/DZ stars with 10,000 < Teff < 15,000 K and
published log Ca/He (input: calib_spec.csv, built from their machine-readable tables 5+6 and
SkyServer DR19 spectrum matches). The Ca K EW is measured on each SDSS spectrum with the same
window and continuum bands used for candidate 1 (scripts/sdss_lines.py).
usage: python3 scripts/ca_calib.py calib_spec.csv"""
import sys, os, numpy as np, pandas as pd, requests
from astropy.io import fits
OUT='data/calib_spec'
def url(r):
    p=int(r.plate); f=f"spec-{p:04d}-{int(r.mjd)}-{int(r.fiberid):04d}.fits"
    base='sdss/spectro/redux/26' if str(r.run2d) in('26','103','104') else f'eboss/spectro/redux/{r.run2d}'
    if str(r.run2d) in('103','104'): base=f'sdss/spectro/redux/{r.run2d}'
    return f"https://data.sdss.org/sas/dr17/{base}/spectra/lite/{p:04d}/{f}", f
def ew_k(fn, hw=8, wide=False):
    d=fits.open(fn)[1].data; lam=10**d['loglam']; f=d['flux'].astype(float); iv=d['ivar'].astype(float)
    ok=(iv>0)&(d['and_mask']==0)
    b,r=((3880,3905),(3990,4010)) if wide else ((3905,3925),(3945,3960))
    if wide: hw=25
    sb=ok&(((lam>b[0])&(lam<b[1]))|((lam>r[0])&(lam<r[1])))
    if sb.sum()<10: return np.nan,np.nan
    c=np.polyval(np.polyfit(lam[sb],f[sb],1,w=np.sqrt(iv[sb])),lam)
    m=ok&(np.abs(lam-3934.78)<hw); dl=np.gradient(lam)[m]
    return np.sum((1-f[m]/c[m])*dl), np.sqrt(np.sum((dl/c[m])**2/iv[m]))
if __name__=='__main__':
    c=pd.read_csv(sys.argv[1]); os.makedirs(OUT,exist_ok=True); rows=[]
    for _,r in c.iterrows():
        u,f=url(r); fn=f'{OUT}/{f}'
        if not os.path.exists(fn):
            x=requests.get(u,timeout=120)
            if not x.ok: print('miss',r['name'],u,x.status_code); continue
            open(fn,'wb').write(x.content)
        e,s=ew_k(fn); ew2,_=ew_k(fn,wide=True)
        rows.append(dict(name=r['name'],sp=r.sp,teff=r.teff,logg=r.logg,caHe=r.caHe,sn=r.snMedian,ew=e,ew_err=s,ew_wide=ew2,file=f))
    pd.DataFrame(rows).to_csv('analysis/ca_calib_ews.csv',index=False); print(len(rows),'measured')
