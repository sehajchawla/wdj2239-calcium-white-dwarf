"""Ca abundance -> accreted mass and accretion rate for candidate 1, with Monte Carlo errors.
Inputs: Teff, logg (GF21), EW(Ca K) = 5.0 +/- 0.9 A (scripts/sdss_lines.py), the empirical
calibration of analysis/ca_calib_ews.csv, and the MWDD He-atmosphere grids/diffusion tables
(scripts/mwdd_tables.py). Steady state: Mdot_Ca = M_Ca,cvz / tau_Ca; bulk Earth Ca mass fraction 1.71%
(Allegre et al. 1995). usage: python3 scripts/accretion.py evolution.js"""
import sys, numpy as np, pandas as pd, subprocess, json
rng=np.random.default_rng(1); N=4000
d=pd.read_csv('analysis/ca_calib_ews.csv'); d=d[(d.ew/d.ew_err>3)&(d.sn>8)&(d.ew>0.5)]
A=np.c_[np.ones(len(d)),np.log10(d.ew),(d.teff-12000)/1000]; co,*_=np.linalg.lstsq(A,d.caHe,rcond=None)
rms=(d.caHe-A@co).std()
# GF21 pure-He fit: Teff 12111 +- 1700 K, log g 8.10 +- 0.33; EW(K) 4.9 +- 0.9 A (ours 5.0, CVG 4.8)
T=rng.normal(12111,1700,N).clip(8600,16400); g=rng.normal(8.10,0.33,N).clip(7.55,8.95); ew=rng.normal(4.9,0.9,N).clip(2.5)
caHe=co[0]+co[1]*np.log10(ew)+co[2]*(T-12000)/1000+rng.normal(0,rms,N)
# grid quantities on a coarse lattice, then interpolate
tg=np.linspace(8500,16500,17); gg=np.linspace(7.55,8.95,8)
args=sum([[f'{a:.0f}',f'{b:.3f}'] for a in tg for b in gg],[])
out=subprocess.run([sys.executable,'-I','scripts/mwdd_tables.py',sys.argv[1]]+args,capture_output=True,text=True).stdout.split('\n')
G=pd.DataFrame([json.loads(l) for l in out if l.startswith('{')])
from scipy.interpolate import RegularGridInterpolator as RGI
def f(col): return RGI((tg,gg),G[col].values.reshape(len(tg),len(gg)))(np.c_[T.clip(tg[0],tg[-1]),g])
M,lq,lt=f('M'),f('logq_cvz'),f('logtau_Ca')
Msun=1.989e33; yr=3.156e7
Mcvz=10**lq*M*Msun; MCa=10**caHe*(40.08/4.003)*Mcvz
mdotCa=MCa/(10**lt*yr); mdot=mdotCa/0.0171; Mtot=MCa/0.0171
q=lambda x:np.percentile(x,[16,50,84])
res={'calib':dict(a=co.round(3).tolist(),rms=round(rms,2),n=len(d)),
 'log_CaHe':q(caHe),'M_WD':q(M),'log_tau_Ca_yr':q(lt),'log_q_cvz':q(lq),
 'log_M_Ca_g':q(np.log10(MCa)),'log_Mdot_Ca':q(np.log10(mdotCa)),'log_Mdot_total':q(np.log10(mdot)),'log_M_accreted_in_cvz_g':q(np.log10(Mtot))}
for k,v in res.items(): print(k, np.round(v,2) if k!='calib' else v)
pd.Series({k:list(np.round(v,3)) if k!='calib' else v for k,v in res.items()}).to_json('analysis/accretion.json',indent=1)
# Minimum-mass screen: azimuthally complete ring at the tidal radius (~1 Rsun), height = stellar
# diameter, optical depth -ln(0.75) for 25% dimming, 1 um grains (rho=3, Q_ext=2; mass scales with size).
Rsun=6.957e10; Rwd=0.0115*Rsun; kappa=3*2/(4*3*1e-4)
Mscreen=2*np.pi*Rsun*2*Rwd*(-np.log(0.75))/kappa
print(f'screen mass {Mscreen:.2e} g ; accreted in 0.5 yr {10**np.median(np.log10(mdot))*0.5*yr:.2e} g')
