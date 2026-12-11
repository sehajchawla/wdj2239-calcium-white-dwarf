"""Injection-recovery for the first-stage selection (scripts/rank.py, selA|selB).
DR4 summary statistics are computed from per-CCD G fluxes; epoch light curves give transit
averages. We rebuild CCD-level samples: each transit -> g_n_obs values drawn around the transit
flux with sigma_ccd = g_flux_error*sqrt(g_n_obs), then compute the same statistics rank.py uses
and apply its cuts with the star's magnitude-bin reference (mad_ref, lt_ref).
usage: python3 scripts/inject.py validate|run ids.csv"""
import sys, glob, os, numpy as np, pandas as pd
from astropy.table import Table
from scipy.stats import skew
D=pd.read_parquet('data/wd_sample.parquet').set_index('source_id')
rng=np.random.default_rng(11)
def load(sid):
    t=Table.read(f'data/lc/{sid}.ecsv').to_pandas()
    t=t[np.isfinite(t.g_flux)&np.isfinite(t.g_flux_error)&(t.g_n_obs>0)]
    return t.g_obs_time.values, t.g_flux.values, t.g_flux_error.values, t.g_n_obs.values.astype(int)
def ccd(tm,f,e,n,model=None,scale=1.0):
    m=np.ones_like(f) if model is None else model
    sig=np.median(e*np.sqrt(n))  # one per-CCD sigma per star (transit errors have outliers)
    return np.concatenate([rng.normal(fi*mi, scale*sig, ni) for fi,ni,mi in zip(f,n,m)])
def noise_scale(sid,tm,f,e,n):
    # match the star's catalogue CCD-level scatter (robust MAD) with the simulated one
    r=D.loc[sid]; sc=1.0
    for _ in range(3):
        sims=[stats(ccd(tm,f,e,n,scale=sc))['rel_mad'] for _ in range(5)]
        sc*=r.rel_mad/np.median(sims)
    return float(np.clip(sc,0.2,3))
def stats(x):
    med=np.median(x); mad=np.median(abs(x-med))
    return dict(low_tail=(med-np.percentile(x,5))/med, min_depth=(med-x.min())/med, hi_tail=(np.percentile(x,95)-med)/med,
                rel_mad=1.4826*mad/med, max_excess=(x.max()-med)/med, skew=skew(x))
def select(s,r):
    asym=(s['low_tail']-s['hi_tail'])/r.mad_ref; dip=s['low_tail']/r.lt_ref
    A=(s['skew']<-1)&(asym>3)&(dip>2)
    min_asym=(s['min_depth']-s['max_excess'])/r.mad_ref
    B=(s['skew']<-0.5)&(min_asym>10)&(s['min_depth']>8*r.mad_ref)
    return bool(A or B)
def box(tm,t0,dur,depth): return np.where((tm>=t0)&(tm<t0+dur),1-depth,1.0)
if __name__=='__main__':
    ids=pd.read_csv(sys.argv[2]).source_id.astype('int64')
    ids=[i for i in ids if os.path.exists(f'data/lc/{i}.ecsv') and i in D.index]
    if sys.argv[1]=='validate':
        out=[]
        for sid in ids:
            tm,f,e,n=load(sid); sc=noise_scale(sid,tm,f,e,n); s=stats(ccd(tm,f,e,n,scale=sc)); r=D.loc[sid]
            out.append(dict(sid=sid,rel_mad_sim=s['rel_mad'],rel_mad_cat=r.rel_mad,lt_sim=s['low_tail'],lt_cat=r.low_tail,
                            sk_sim=s['skew'],sk_cat=r.phot_g_flux_skewness,sel_sim=select(s,r),sel_cat=bool(r.selA or r.selB),scale=sc))
        o=pd.DataFrame(out); print(len(o)); print((o.rel_mad_sim/o.rel_mad_cat).describe()); print((o.lt_sim/o.lt_cat).describe())
        print(pd.crosstab(o.sel_cat,o.sel_sim)); o.to_csv('analysis/inject_validate.csv',index=False)
    else:
        depths=[0.05,0.1,0.2,0.3,0.5]; durs=[1,3,10,30,100,180,365,730]  # days
        res=[]
        for sid in ids:
            tm,f,e,n=load(sid); r=D.loc[sid]; sc=noise_scale(sid,tm,f,e,n)
            if any(select(stats(ccd(tm,f,e,n,None,sc)),r) for _ in range(5)): continue  # passes with no dip: not usable
            for dp in depths:
                for du in durs:
                    for k in range(4):
                        t0=rng.uniform(tm.min()-du, tm.max())
                        m=box(tm,t0,du,dp); nin=int((m<1).sum())
                        rec=select(stats(ccd(tm,f,e,n,m,sc)),r) if nin>0 else False
                        res.append(dict(sid=sid,G=r.phot_g_mean_mag,depth=dp,dur=du,n_in=nin,rec=rec))
        o=pd.DataFrame(res); print('stars used',o.sid.nunique()); o.to_csv('analysis/inject_results.csv',index=False)
        print(o.groupby(['depth','dur']).rec.mean().unstack().round(2))
        print('given >=1 transit in event:'); print(o[o.n_in>0].groupby(['depth','dur']).rec.mean().unstack().round(2))
        o['Gbin']=pd.cut(o.G,[14,16,17,18,18.5,19,19.5,20])
        print('by G (events covered by >=1 transit, durations 30-365 d):')
        print(o[(o.n_in>0)&o.dur.between(30,365)].groupby(['Gbin','depth'],observed=True).rec.mean().unstack().round(2))
