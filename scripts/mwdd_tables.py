"""Parse (as data only, no code execution) the He-atmosphere cooling grids and DB
diffusion-timescale tables embedded in the Montreal White Dwarf Database evolution page
(montrealwhitedwarfdatabase.org/evolution_assets/evolution.js) and interpolate them.
usage: python3 -I mwdd_tables.py evolution.js Teff logg [Teff logg ...]"""
import sys, re, json, numpy as np
from scipy.interpolate import RectBivariateSpline
txt=open(sys.argv[1]).read()
def arr(name):
    i=txt.index(f'var {name}'); j=txt.index('[',i); d=0
    for k in range(j,len(txt)):
        d+= txt[k]=='['; d-= txt[k]==']'
        if d==0: break
    s=re.sub(r'//[^\n]*','',txt[j:k+1]).replace("'",'"')
    s=re.sub(r',\s*\]',']',s)
    return json.loads(s)
T=np.array(arr('teffagef'),float); G=np.array(arr('glogagef'),float)
M=np.array(arr('xmassthin'),float); R=np.array(arr('radiusthin'),float); A=np.array(arr('agethin'),float)
el=arr('elemnameDB'); tt=np.array(arr('ttDB'),float); gg=np.array(arr('ggDB'),float)
tau=np.array(arr('tauDB'),float); lqc=np.array(arr('lqcDB'),float)
def sp(x,y,z): 
    o=np.argsort(x); return RectBivariateSpline(x[o],y,z[o],kx=3,ky=min(3,len(y)-1))
fM,fR,fA=sp(T,G,M),sp(T,G,R),sp(T,G,A); fq=sp(tt,gg,lqc)
ftau={e:sp(tt,gg,tau[:,:,i]) for i,e in enumerate(el)}
out=[]
for t,g in zip(map(float,sys.argv[2::2]),map(float,sys.argv[3::2])):
    r=dict(Teff=t,logg=g,M=fM(t,g)[0,0],R=fR(t,g)[0,0],age_Gyr=fA(t,g)[0,0]/1e9,logq_cvz=fq(t,g)[0,0])
    r.update({f'logtau_{e}':ftau[e](t,g)[0,0] for e in el if e in('Ca','Mg','Fe','Si','O')})
    out.append(r); print(json.dumps({k:round(v,4) for k,v in r.items()}))
