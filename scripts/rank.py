"""Rank DR4 white dwarfs for dip/eclipse-like behaviour using per-source flux statistics.

Idea: an eclipse or debris transit makes the flux distribution skewed toward low values
(a few faint epochs, most at baseline). We measure the low-tail extent relative to the
typical noise of white dwarfs at the same magnitude, and require negative skewness.
"""
import glob, numpy as np, pandas as pd

df = pd.concat([pd.read_parquet(f).rename(columns=str.lower) for f in sorted(glob.glob('data/wd_chunks/*.parquet'))])
df.columns = [c.lower() for c in df.columns]
df = df.drop_duplicates('source_id')
df['abs_g'] = df.phot_g_mean_mag + 5 * np.log10(df.parallax / 100)
med = df.phot_g_flux_median
df['low_tail'] = (med - df.phot_g_pc05) / med          # fractional depth of 5th percentile
df['min_depth'] = (med - df.phot_g_flux_min) / med      # deepest single point
df['hi_tail'] = (df.phot_g_pc95 - med) / med
df['rel_mad'] = 1.4826 * df.phot_g_flux_mad / med

# Clean sample: isolated, well-measured sources
clean = ((df.ipd_frac_multi_peak <= 5) & (df.blended == 0) & (df.phot_g_n_cal >= 200)
         & (df.phot_g_mean_mag < 19.5) & (df.phot_bp_n_contaminated_transits <= 5))
df['clean'] = clean

# Expected low-tail for a constant star: median rel_mad in 0.25-mag bins (clean sample)
bins = np.arange(9, 20.75, 0.25)
df['gbin'] = pd.cut(df.phot_g_mean_mag, bins)
ref = df[clean].groupby('gbin', observed=True).agg(mad_ref=('rel_mad', 'median'),
                                                   lt_ref=('low_tail', 'median'))
df = df.join(ref, on='gbin')
# Asymmetry: low tail much larger than high tail -> dimming events, not symmetric noise/pulsation
df['asym'] = (df.low_tail - df.hi_tail) / df.mad_ref
df['dip_sig'] = df.low_tail / df.lt_ref

df['max_excess'] = (df.phot_g_flux_max - med) / med
# (A) broad dimming: 5th percentile far below the noise expectation
selA = (df.phot_g_flux_skewness < -1.0) & (df.asym > 3) & (df.dip_sig > 2)
# (B) short eclipses (<5% of epochs): faintest point far deeper than the brightest excursion
df['min_asym'] = (df.min_depth - df.max_excess) / df.mad_ref
selB = (df.phot_g_flux_skewness < -0.5) & (df.min_asym > 10) & (df.min_depth > 8 * df.mad_ref)
df['selA'], df['selB'] = selA, selB
cand = df[clean & (selA | selB)]
cand = cand.sort_values('min_asym', ascending=False)
cols = ['source_id', 'ra', 'dec', 'phot_g_mean_mag', 'bp_rp', 'abs_g', 'parallax', 'ruwe',
        'phot_g_flux_skewness', 'low_tail', 'min_depth', 'hi_tail', 'asym', 'dip_sig',
        'min_asym', 'selA', 'selB', 'phot_variable_flag', 'phot_variable_best_class', 'phot_g_n_cal']
df.drop(columns='gbin').to_parquet('data/wd_sample.parquet')
cand[cols].to_csv('data/dip_candidates.csv', index=False)
print(f'sample {len(df)}, clean {clean.sum()}, candidates {len(cand)}')
print(cand.phot_variable_best_class.replace('', 'none').value_counts().to_string())
print(cand[cols].head(40).to_string())
