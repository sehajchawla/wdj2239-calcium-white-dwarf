"""Final dimming-candidate list with a stricter white-dwarf cut.
Keeps vetted REAL-candidates that: have parallax/error > 8; lie well inside the WD locus
(M_G > 3.25*(BP-RP) + 10.5, cleaner than the selection cut 3.0*(BP-RP)+9.2); are not in the crowded
inner Galaxy (|l|<30, |b|<10);
are not flagged as CV/eclipsing-binary-like in Gaia DR3 classes (listed separately); and adds MWDD types.
usage: python3 scripts/final_candidates.py"""
import pandas as pd, numpy as np
v=pd.read_csv('data/vetted.csv'); s=pd.read_parquet('data/wd_sample.parquet')
x=pd.read_parquet('analysis/mwdd_spectypes.parquet')[['source_id','spectype','teff','wdid']]
r=v[v.verdict=='REAL-candidate'][['source_id','n','n_dip5','min_rel','bp_in_dip','rp_in_dip']].merge(
  s[['source_id','ra','dec','phot_g_mean_mag','bp_rp','abs_g','parallax','parallax_error','ruwe','l','b','phot_variable_best_class']],on='source_id').merge(x,on='source_id',how='left')
r['plx_snr']=r.parallax/r.parallax_error
r['bulge']=((r.l<30)|(r.l>330))&(r.b.abs()<10)  # crowded inner Galaxy: blends dominate
r['wd_strict']=(r.plx_snr>8)&(r.abs_g>3.25*r.bp_rp+10.5)&~r.bulge
r['binary_like']=(r.phot_variable_best_class.fillna('').isin(['CV','ECL'])|r.spectype.fillna('').str.contains('CV'))&~r.spectype.fillna('').str.contains('Z')  # Gaia ECL class is also given to debris transiters
# genuine: deepest point < 0.85 and physical colour ratios (a negative/garbage BP or RP can fake the achromatic test)
r['genuine']=r.wd_strict&~r.binary_like&(r.min_rel<0.85)&(r.bp_in_dip>0)&(r.rp_in_dip>0)
r.sort_values(['wd_strict','binary_like','min_rel'],ascending=[False,True,True]).to_csv('analysis/final_candidates.csv',index=False)
pd.set_option('display.width',250)
print(r[['source_id','phot_g_mean_mag','bp_rp','abs_g','plx_snr','l','b','n_dip5','min_rel','phot_variable_best_class','spectype','wdid','wd_strict','binary_like']].sort_values(['wd_strict','binary_like'],ascending=[False,True]).round(2).to_string())
print('strict WD, not binary-like:',int((r.wd_strict&~r.binary_like).sum()),'| genuine (also depth<0.85, physical colours):',int(r.genuine.sum()),'of',len(r))
print(r[r.genuine][['source_id','spectype','wdid','min_rel']].to_string())
