import sys, os, concurrent.futures as cf
sys.path.insert(0, os.path.dirname(__file__)); from tap import run
N=48; MAX=6917529027641081856  # 2^62.6 approx: max source_id = 12*4^12 * 2^35
STEP=MAX//N+1
Q="""SELECT g.source_id,g.ra,g.dec,g.l,g.b,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.ruwe,
g.phot_g_mean_mag,g.phot_bp_mean_mag,g.phot_rp_mean_mag,g.bp_rp,g.phot_g_mean_flux_over_error,g.phot_g_n_obs,
g.phot_variable_flag,g.phot_variable_score,g.phot_variable_best_class,g.ipd_frac_multi_peak,g.ipd_gof_harmonic_amplitude,g.blended,
a.phot_g_n_outlier,a.phot_g_n_cal,a.num_noisy_ccd,a.phot_g_flux_standard_deviation,a.phot_g_flux_skewness,a.phot_g_flux_kurtosis,
a.phot_g_pc05,a.phot_g_pc95,a.phot_g_flux_uwv,a.phot_g_flux_median,a.phot_g_flux_mad,a.phot_g_flux_min,a.phot_g_flux_max,
a.phot_g_flux_first_quartile,a.phot_g_flux_third_quartile,a.phot_g_stetson_index,a.phot_g_const_prob,a.phot_g_abbe_value,a.phot_g_harmonic_amplitude,
a.phot_bp_flux_skewness,a.phot_rp_flux_skewness,a.phot_bp_pc05,a.phot_bp_flux_median,a.phot_rp_pc05,a.phot_rp_flux_median,a.phot_bp_n_contaminated_transits,a.phot_bp_n_blended_transits
FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_photometry AS a ON a.source_id=g.source_id
WHERE g.parallax > 2 AND g.parallax_over_error > 5 AND g.phot_g_mean_mag < 20.5 AND g.bp_rp < 1.6
AND g.parallax > 100*POWER(10, (3.0*g.bp_rp + 9.2 - g.phot_g_mean_mag)/5)
AND g.source_id >= {lo} AND g.source_id < {hi}"""
os.makedirs('data/wd_chunks',exist_ok=True)
def job(i):
    out=f'data/wd_chunks/c{i:02d}.parquet'
    if os.path.exists(out): return i,'cached'
    for attempt in range(3):
        try: df=run(Q.format(lo=i*STEP,hi=(i+1)*STEP),out); return i,len(df)
        except Exception as e: err=e
    return i,f'FAIL {err}'
if __name__=="__main__":
 with cf.ThreadPoolExecutor(4) as ex:
    for i,r in ex.map(job,range(N)): print(i,r,flush=True)
