"""Grain-size constraint for the 2015 dimming of WDJ2239+6655 from the BP and RP epoch photometry.
Observed: bootstrap of the dimmed (2015.27-2015.78) vs baseline transits -> tau_BP/tau_RP.
Model: optically thin dust screen, Mie extinction (miepython), Q_ext averaged over approximate
BP (330-680 nm) and RP (630-1050 nm) bands weighted by a 12,200 K blackbody photon spectrum.
Size distributions: single size a, and dn/da ~ a^-3.5 from a_min to 1 mm.
Compositions: astronomical-silicate-like (m = 1.70 + 0.03i) and forsterite-like (1.63 + 0.0003i).
Writes analysis/grain_size.json and figures/grain_size.png"""
import json, numpy as np, pandas as pd, miepython
from astropy.table import Table
from astropy.time import Time
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
t=Table.read('data/lc/2212797391765189760.ecsv').to_pandas()
rng=np.random.default_rng(2)
obs={}
for b in ('bp','rp'):
    d=t[np.isfinite(t[f'{b}_flux'])&np.isfinite(t[f'{b}_obs_time'])]
    yr=Time(d[f'{b}_obs_time'].values+2455197.5,format='jd').decimalyear
    w=(yr>=2015.25)&(yr<=2015.80); f=d[f'{b}_flux'].values
    obs[b]=(f[w],f[~w])
bs=[]
for _ in range(20000):
    r={}
    for b,(fi,fo) in obs.items():
        r[b]=np.median(rng.choice(fi,fi.size))/np.median(rng.choice(fo,fo.size))
    bs.append((r['bp'],r['rp']))
bs=np.array(bs); ok=(bs<1).all(1); tr=np.log(bs[ok,0])/np.log(bs[ok,1])
p=lambda x:np.percentile(x,[2.5,16,50,84,97.5])
res={'n_dip':{b:int(v[0].size) for b,v in obs.items()},'flux_ratio_bp':p(bs[:,0]).round(3).tolist(),
     'flux_ratio_rp':p(bs[:,1]).round(3).tolist(),'bp_over_rp':p(bs[:,0]/bs[:,1]).round(3).tolist(),
     'tau_bp_over_tau_rp':p(tr).round(3).tolist()}
# Mie model
h,c,k=6.626e-27,2.998e10,1.381e-16
def band(l0,l1): 
    l=np.linspace(l0,l1,60); x=h*c/(l*1e-7*k*12200); w=1/(l**4*(np.exp(x)-1)) # photons ~ B_lambda*lambda
    return l,w/w.sum()
BP,RP=band(330,680),band(630,1050)
a_grid=np.logspace(-2.3,2,180)  # micron
def Qbar(m,bandd):
    l,w=bandd; out=[]
    for a in a_grid:
        x=2*np.pi*a*1e3/l; q=miepython.efficiencies_mx(m,x)[0] if hasattr(miepython,'efficiencies_mx') else miepython.mie(m,x)[0]
        out.append(np.sum(w*q))
    return np.array(out)
model={}
for name,m in (('astrosilicate',1.70-0.03j),('forsterite',1.63-0.0003j)):
    qb,qr=Qbar(m,BP),Qbar(m,RP)
    single=qb/qr
    # power law q=3.5 from a_min to 1000 um: tau ~ int Q pi a^2 a^-3.5 da
    A=np.logspace(-2.3,3,400); 
    qbA=np.interp(np.log(A),np.log(a_grid),qb,right=2.0); qrA=np.interp(np.log(A),np.log(a_grid),qr,right=2.0)
    wgt=A**2*A**-3.5*A  # per d ln a
    pl=[]
    for amin in a_grid:
        s=A>=amin; pl.append(np.trapezoid(qbA[s]*wgt[s],np.log(A[s]))/np.trapezoid(qrA[s]*wgt[s],np.log(A[s])))
    model[name]=dict(single=single,powerlaw=np.array(pl))
lo=res['tau_bp_over_tau_rp'][0]   # 2.5th percentile of observed tau ratio
for name,mm in model.items():
    pl=mm['powerlaw']; bad=a_grid[pl>res['tau_bp_over_tau_rp'][4]]  # bluer than allowed (97.5%)
    res[f'{name}_powerlaw_amin_lower_limit_um']=float(bad.max()) if bad.size else None
    res[f'{name}_single_size_excluded_below_um']=float(a_grid[(mm['single']>res['tau_bp_over_tau_rp'][4])].max())
    res[f'{name}_small_grain_limit_ratio']=float(mm['single'][0])
print(json.dumps(res,indent=1)); json.dump(res,open('analysis/grain_size.json','w'),indent=1)
fig,ax=plt.subplots(figsize=(6,3.8))
for name,ls in (('astrosilicate','-'),('forsterite','--')):
    ax.plot(a_grid,model[name]['single'],'k'+ls,lw=1,label=f'{name}, single size')
    ax.plot(a_grid,model[name]['powerlaw'],'C0'+ls,lw=1.5,label=f'{name}, $a^{{-3.5}}$ from $a_{{min}}$')
q=res['tau_bp_over_tau_rp']; ax.axhspan(q[0],q[4],color='C1',alpha=.2); ax.axhspan(q[1],q[3],color='C1',alpha=.35)
ax.axhline(q[2],color='C1'); ax.set(xscale='log',xlabel='grain radius $a$ or $a_{min}$ ($\\mu$m)',ylabel=r'$\tau_{BP}/\tau_{RP}$',ylim=(0,2.2))
ax.legend(fontsize=7); fig.tight_layout(); fig.savefig('figures/grain_size.png',dpi=130)
