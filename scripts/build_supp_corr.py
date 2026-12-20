#!/usr/bin/env python3
"""Assemble revised supplementary tables (iMetaOmics Correspondence, IMO2-26-00458).
18 tables, numbered by main-text first-citation order. Output xlsx to /workspace (S3-safe copy after)."""
import json, os
import numpy as np, pandas as pd

REV = '/workspace/rev'
OLD = '/mnt/results/supplementary_tables_LDG.xlsx'
OUT = '/workspace/supplementary_tables_LDG_revised.xlsx'

HAB_ORDER = ['soil_natural','soil_agricultural','freshwater','marine_planktonic','marine_sediment',
             'wastewater','urban_built','plant_rhizosphere','plant_phyllosphere','human_gut',
             'animal_gut','animal_skin']
PRETTY = {'soil_natural':'Soil (natural)','soil_agricultural':'Soil (agricultural)',
          'freshwater':'Freshwater','marine_planktonic':'Marine (planktonic)',
          'marine_sediment':'Marine (sediment)','wastewater':'Wastewater',
          'urban_built':'Urban / built','plant_rhizosphere':'Plant rhizosphere',
          'plant_phyllosphere':'Plant phyllosphere','human_gut':'Human gut',
          'animal_gut':'Animal gut','animal_skin':'Animal skin/surface'}

def ci(r, lo, hi, nd=2):
    return f'{r:.{nd}f} ({lo:.{nd}f}\u2013{hi:.{nd}f})'

from decimal import Decimal, ROUND_HALF_UP
def _hu(v, nd=2):
    """Half-up rounding on the decimal repr (avoids binary-float 1.855 -> 1.85)."""
    return Decimal(repr(float(v))).quantize(Decimal(1).scaleb(-nd), rounding=ROUND_HALF_UP)

def ci_hu(r, lo, hi, nd=2):
    """ci() with half-up rounding; CIs containing negatives use 'to' + Unicode minus."""
    def fmt(d):
        return f'{d:.{nd}f}'.replace('-', '\u2212')
    rd, lod, hid = _hu(r, nd), _hu(lo, nd), _hu(hi, nd)
    if lod < 0:
        return f'{fmt(rd)} ({fmt(lod)} to {fmt(hid)})'
    return f'{fmt(rd)} ({fmt(lod)}\u2013{fmt(hid)})'

old = pd.ExcelFile(OLD)
sheets = {}
legends = []

# ---------- S1: dataset summary (carry old Table 1) ----------
t1 = json.load(open('/workspace/ldg/ms_tables_v3.json'))['t1']
s1 = pd.DataFrame(t1['rows'], columns=t1['header'])
sheets['Table S1'] = s1
legends.append(('Table S1', 'The twelve-habitat MicrobeAtlas analysis dataset. Samples carrying multiple habitat labels (e.g. agricultural and natural soil) are counted once in each relevant habitat, so habitat sample counts sum to 360,868 assignments from 352,941 unique samples. Grid cells are 1\u00b0 \u00d7 1\u00b0 cells with \u2265 3 samples.'))

# ---------- S2: gradient metrics + shape classification + FDR ----------
p02 = pd.read_csv('/workspace/data/processed/p02_gradient_metrics.csv')
p01 = pd.read_csv('/workspace/data/processed/p01_shape_classification.csv')
pval = p02['slope_p'].to_numpy(float)
order = np.argsort(pval); ranked = pval[order]; m = len(ranked)
q_sorted = ranked * m / (np.arange(m) + 1)
q_sorted = np.minimum.accumulate(q_sorted[::-1])[::-1]  # monotone step-up, in sorted order
fdr = np.empty(m); fdr[order] = q_sorted
p02['slope_p_fdr'] = np.minimum(fdr, 1).round(4)
cls_col = [c for c in p01.columns if 'class' in c.lower() or 'shape' in c.lower()]
mrg = p02.merge(p01[['habitat'] + cls_col], on='habitat', how='left')
mrg['significant'] = np.where((mrg.ratio_lo > 1) | (mrg.ratio_hi < 1), 'yes', 'no')
s2 = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in mrg.habitat],
    'Grid cells': mrg.n_grids,
    'Observed range (\u00b0|lat|)': [f'{a}\u2013{b}' for a, b in zip(mrg.obs_lo, mrg.obs_hi)],
    'Ratio 10\u00b0/50\u00b0 (95% CI)': [ci(*r) for r in mrg[['ratio_10v50','ratio_lo','ratio_hi']].itertuples(index=False)],
    'Significant (CI excludes 1)': mrg.significant,
    'Slope per 10\u00b0 (10\u201350\u00b0 window)': mrg.slope_per10.round(4),
    'Slope P': mrg.slope_p.map(lambda x: f'{x:.3g}'),
    'Slope P (BH-FDR)': mrg.slope_p_fdr,
    'Latitude of fitted peak': mrg.lat_of_peak,
    'Amplitude (max/min, 95% CI)': [ci(*r) for r in mrg[['amplitude','ampl_lo','ampl_hi']].itertuples(index=False)],
    'Deviance explained (latitude only)': mrg.dev_lat_only.round(4),
    'Deviance explained (full model)': mrg.dev_full.round(4),
    'Shape classification': mrg[cls_col[0]] if cls_col else '',
})
sheets['Table S2'] = s2
legends.append(('Table S2', 'Per-habitat latitudinal gradient metrics from grid-level GAMs (log median rich90 ~ s(|latitude|) + s(log sample size) + WGS fraction). Ratio = fitted richness at 10\u00b0 vs. 50\u00b0 |latitude| with 95% CI from 2,000 posterior-simulation draws; curves interpreted only within the observed robust range (2.5\u201397.5% quantiles). Significance: ratio 95% CI excludes 1 (equivalent to two-sided P < 0.05). Slope = linear fit within 10\u201350\u00b0; BH-FDR across the twelve habitats. Shape classification describes the fitted curve only; statistical support is defined solely by the ratio CI column. Values are the reproducible output of the archived pipeline (seed = 1; mgcv 1.9.4) and supersede the previous submission, from which they differ by \u2264 0.02 (Monte-Carlo/package-version noise; no conclusion affected).'))

# ---------- S3: joint GAM ----------
lrt = pd.read_csv(f'{REV}/joint_gam_lrt.csv').set_index('stat')['value']
byh = pd.read_csv(f'{REV}/joint_gam_byhabitat.csv')
dsc = pd.read_csv(f'{REV}/soil_contrast_diffsmooth.csv')
s3a = pd.DataFrame({'Term': [PRETTY.get(h, h) for h in byh.habitat],
                    'Deviation smooth edf': byh.edf.round(2), 'F': byh.F.round(2),
                    'P': byh.p_value.map(lambda x: f'{x:.3g}')})
s3b = pd.DataFrame({'Statistic': ['LRT \u0394deviance', 'LRT \u0394df', 'LRT P',
                                  'Soil contrast: difference smooth edf', 'Soil contrast: F', 'Soil contrast: P'],
                    'Value': [f"{lrt['LRT_dev']:.1f}", f"{lrt['LRT_df']:.1f}", '< 2.2 \u00d7 10\u207b\u00b9\u2076',
                              f"{dsc.loc[0,'edf']:.2f}", f"{dsc.loc[0,'F']:.2f}", f"{dsc.loc[0,'p_value']:.3f}"]})
# assemble as one sheet with blocks (positional string matrix; written with header=False)
BLOCK_SHEETS = set()
def blocks_sheet(blocks):
    name = None
    ncols = max(df.shape[1] for _, df in blocks)
    mats = []
    for title, df in blocks:
        mat = [[title] + [''] * (ncols - 1),
               [str(c) for c in df.columns] + [''] * (ncols - df.shape[1])]
        mat += [[str(v) for v in row] + [''] * (ncols - df.shape[1])
                for row in df.itertuples(index=False)]
        mat.append([''] * ncols)
        mats.append(pd.DataFrame(mat))
    out = pd.concat(mats, ignore_index=True)
    out.attrs['block'] = True
    return out
s3a.columns = ['Habitat', 'Deviation smooth edf', 'F', 'P']
sheets['Table S3'] = blocks_sheet([
    ('A. Joint-model LRT (habitat-specific latitude smooths vs. one shared smooth)', s3b.iloc[:3].rename(columns={'Statistic':'Term','Value':'Value'})),
    ('B. Per-habitat deviation smooths (difference from shared smooth)', s3a),
    ('C. Natural vs. agricultural soil: difference smooth', s3b.iloc[3:].rename(columns={'Statistic':'Term','Value':'Value'}))])
legends.append(('Table S3', 'Formal test of cross-habitat heterogeneity. A joint GAM with a shared latitude smooth plus habitat-specific deviation smooths was compared with the shared-smooth model by a likelihood-ratio test (A); per-habitat deviation smooths identify which habitats drive the heterogeneity (B); a direct natural-vs-agricultural soil contrast uses a difference smooth (C).'))

# ---------- S4: exclusive soils ----------
ex = pd.read_csv(f'{REV}/soil_exclusive_ratios.csv')
_set_labels = {
    'grids_soil_natural_only.csv': 'Natural soil only (dual-labeled samples excluded)',
    'grids_soil_ag_only.csv': 'Agricultural soil only (dual-labeled samples excluded)',
    'grids_soil_natural_only_restrictedlat.csv': 'Natural soil only, restricted to the agricultural latitudinal range',
    'grids_soil_ag_only_restrictedlat.csv': 'Agricultural soil only, restricted latitudinal range'}
s4 = pd.DataFrame({
    'Set': [_set_labels[s] for s in ex['set']],
    'Grid cells': ex.n_grids, 'GAM k': ex.k,
    'Ratio 10\u00b0/50\u00b0 (95% CI)': [ci(*r) for r in ex[['ratio10_50','lo','hi']].itertuples(index=False)],
    'Deviance explained': ex.dev_expl})
sheets['Table S4'] = s4
legends.append(('Table S4', 'Mutually exclusive soil labels. 1,068 dual-labeled samples were excluded; the natural-soil reverse gradient persists in natural-only grids, while the agricultural-only estimate is imprecise (96 grid cells). Restricted-range variants (both soils limited to the shared observed latitudinal range) give the same conclusions.'))

# ---------- S5: study RE ----------
sre = pd.read_csv(f'{REV}/study_re_diagnostics.csv')
s5 = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in sre.habitat],
    'Grid cells': sre.n_grids, 'Studies': sre.n_studies,
    'Ratio, no RE (95% CI)': [ci(*r) for r in sre[['ratio0','r0_lo','r0_hi']].itertuples(index=False)],
    'Ratio, study RE (95% CI)': [ci(*r) for r in sre[['ratio1','r1_lo','r1_hi']].itertuples(index=False)],
    'Direction unchanged': ['yes' if np.sign(np.log(a)) == np.sign(np.log(b)) else 'no (n.s. both)' for a, b in zip(sre.ratio0, sre.ratio1)],
    'Deviance (no RE)': sre.dev0.round(3), 'Deviance (study RE)': sre.dev1.round(3),
    'Study SD': sre.study_sd.round(2), 'Residual SD': sre.resid_sd.round(2),
    'Converged': sre.converged})
sheets['Table S5'] = s5
legends.append(('Table S5', 'Study-composition adjustment: grid-level GAMs with study identity as a random effect. Every supported gradient kept its direction; the three habitats whose point estimate crosses unity under the adjustment (marine sediment, phyllosphere, animal gut) are non-significant on both sides, with CIs spanning 1 throughout. Ratio CIs from 2,000 posterior-simulation draws with the study effect excluded from prediction.'))

# ---------- S6: sample-level battery (filled when background job lands) ----------
batt_path = '/mnt/shared-workspace/shared/sample_level_battery.csv'
mund_path = '/mnt/shared-workspace/shared/mundlak_decomposition.csv'
if os.path.exists(batt_path):
    batt = pd.read_csv(batt_path)
    mund = pd.read_csv(mund_path) if os.path.exists(mund_path) else pd.DataFrame()
    s6a = batt.rename(columns={'habitat': 'Habitat', 'n_samples': 'Samples', 'n_studies': 'Studies',
                               'median_study_latspan': 'Median within-study lat. span (\u00b0)',
                               'plain': 'Unweighted', 'study_balanced': 'Study-balanced',
                               'grid_balanced': 'Grid-balanced', 'with_project_RE': '+ Study random effect'})
    s6a['Habitat'] = [PRETTY.get(h, h) for h in s6a['Habitat']]
    blocks = [('A. Sample-level GAM ratios (10\u00b0/50\u00b0) under four weighting schemes', s6a)]
    if len(mund):
        s6b = mund.rename(columns={'habitat': 'Habitat', 'b_within': 'Within-study slope', 'p_within': 'P (within)',
                                   'b_between': 'Between-study slope', 'p_between': 'P (between)'})
        s6b['Habitat'] = [PRETTY.get(h, h) for h in s6b['Habitat']]
        blocks.append(('B. Mundlak within/between-study decomposition (linear)', s6b))
    sheets['Table S6'] = blocks_sheet(blocks)
else:
    sheets['Table S6'] = pd.DataFrame({'Status': ['PENDING: sample-level battery job still running; see response letter for completed values.']})
legends.append(('Table S6', 'Sample-level mixed-model battery (n = 359,994 habitat assignments): GAMs of log rich90 on |latitude| with log sequencing effort and technology covariates, under four schemes (unweighted; study-balanced; grid-balanced; + study random effect). Gradient directions are preserved in all six supported habitats under the unweighted and grid-balanced schemes and in five of six under study-balanced weighting, the exception being marine planktonic (0.886, 0.842\u20130.931), whose estimate falls below unity when large ocean-survey studies are downweighted. The study-random-effect scheme behaves differently because individual studies are latitudinally compact (77% of 6,913 studies are single-latitude; 94% span < 5\u00b0), so the random effect is partly aliased with |latitude|; the grid-level model therefore remains primary. Panel B: Mundlak decomposition separating within- from between-study latitudinal signal.'))

# ---------- S7: catalog bias ----------
catb = pd.read_csv(f'{REV}/catalog_bias_ci.csv')
s7 = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in catb.habitat],
    'Grid cells with read data': catb.n,
    'Ratio, unadjusted (95% CI)': [ci_hu(*r) for r in catb[['ratio_base','base_lo','base_hi']].itertuples(index=False)],
    'Ratio, unmapped-fraction covariate (95% CI)': [ci_hu(*r) for r in catb[['ratio_adj','adj_lo','adj_hi']].itertuples(index=False)]})
sheets['Table S7'] = s7
legends.append(('Table S7', 'Reference-catalog bias adjustment: gradient ratios recomputed with the per-grid mean unmapped-read fraction as a covariate. Because tropical samples map less completely, adjustment strengthens classic gradients and weakens reverse ones; no supported gradient changes direction. The agricultural-soil estimate is unstable (few grid cells) and is not interpreted.'))

# ---------- S8: mapping-rate strata ----------
mrd = pd.read_csv(f'{REV}/mapping_rate_distribution.csv')
mrs = pd.read_csv(f'{REV}/mapping_rate_stratified_ratios.csv')
s8a = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in mrd.habitat], 'Samples': mrd.n,
    'Mapped fraction, median (IQR)': [f'{m:.2f} ({a:.2f}\u2013{b:.2f})' for m, a, b in zip(mrd.mapped_median, mrd.mapped_p25, mrd.mapped_p75)],
    'Spearman \u03c1 vs. |latitude|': mrd.rho_lat.round(3),
    'P': mrd.p_lat.map(lambda x: f'{x:.3g}')})
s8b = pd.DataFrame({
    'Habitat': [PRETTY.get(h, h) for h in mrs.habitat], 'Set': mrs['set'],
    'Grid cells': mrs.n_grids, 'Samples': mrs.n_samples,
    'Ratio 10\u00b0/50\u00b0 (95% CI)': [ci(*r) for r in mrs[['ratio','lo','hi']].itertuples(index=False)]})
sheets['Table S8'] = blocks_sheet([
    ('A. Per-sample mapped-read fraction by habitat and its latitudinal trend', s8a),
    ('B. Gradient ratios under mapping-rate strata and distribution-matched resampling', s8b)])
legends.append(('Table S8', 'Reference-catalog coverage diagnostics. (A) Per-sample mapped-read fraction (median, IQR) and its Spearman correlation with |latitude|; a positive \u03c1 means tropical samples map less completely. (B) Gradient ratios on mapping-rate strata (\u2265 25%/\u2265 50% mapped) and under distribution-matched resampling between latitudinal bands; hard thresholds discard 60\u201396% of samples and are shown for transparency, while the resampling preserves sample size and is the interpretable check.'))

# ---------- S9: spatial ----------
sp = pd.read_csv(f'{REV}/spatial_sensitivity.csv')
s9 = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in sp.habitat], 'Grid cells': sp.n_grids,
    "Moran's I": sp.morans_I.round(3), 'Moran P': sp.moran_p.map(lambda x: f'{x:.3g}'),
    'Ratio, base (95% CI)': [ci(*r) for r in sp[['ratio_base','base_lo','base_hi']].itertuples(index=False)],
    'Ratio, spatial GAM (95% CI)': [ci(*r) for r in sp[['ratio_spatial','sp_lo','sp_hi']].itertuples(index=False)],
    'Direction unchanged': ['yes' if np.sign(np.log(a)) == np.sign(np.log(b)) else 'no (n.s. both)' for a, b in zip(sp.ratio_base, sp.ratio_spatial)]})
sheets['Table S9'] = s9
legends.append(('Table S9', 'Spatial-autocorrelation sensitivity. Moran\u2019s I of grid-level residuals, and gradient ratios from a GAM adding a two-dimensional s(longitude, latitude) smooth. Directions are unchanged in all twelve habitats; three supported gradients (natural soil, human gut, wastewater) remain significant under this deliberately conservative fit, in which the spatial surface can absorb genuine latitudinal signal.'))

# ---------- S10: climate exposure ----------
exm = pd.read_csv(f'{REV}/exposure_metrics_full.csv')
expo_score = {'freshwater': 3, 'marine_planktonic': 3, 'marine_sediment': 3, 'soil_natural': 3, 'soil_agricultural': 3,
              'plant_rhizosphere': 2, 'plant_phyllosphere': 2, 'human_gut': 1, 'animal_gut': 1, 'animal_skin': 1,
              'wastewater': 0, 'urban_built': 0}
exm['exposure'] = exm.habitat.map(expo_score)
s10 = pd.DataFrame({
    'Habitat': [PRETTY[h] for h in exm.habitat], 'Climate-exposure score (a priori)': exm.exposure,
    'log ratio': np.log(exm.ratio_10v50).round(3),
    'Slope per 10\u00b0': exm.slope_per10.round(4),
    'Amplitude (max/min)': exm.amplitude.round(2),
    'Deviance (full model)': exm.dev_full.round(3)})
sheets['Table S10'] = s10
legends.append(('Table S10', 'Climate-exposure test. Habitats scored a priori by direct exposure to ambient climate (free-living = 3, plant-associated = 2, host-associated = 1, engineered = 0) before seeing the gradient estimates. Across n = 12 habitats, exposure scores showed no association with gradient strength or direction (Spearman \u03c1 = \u22120.30, P = 0.35 for the log ratio; equivalently null for slope- and amplitude-based measures). A quadratic-coefficient metric yields \u03c1 = \u22120.68 (P = 0.016) on the same data, illustrating how curvature metrics conflate direction with shape.'))

# ---------- S11: mediation ----------
seq = pd.read_csv(f'{REV}/mediation_sequences.csv')
boot = pd.read_csv(f'{REV}/mediation_bootstrap.csv')
s11a = seq.copy()
s11a['Habitat'] = [PRETTY.get(h, h) for h in s11a.habitat]
s11a = s11a.rename(columns={'mediator': 'Mediator(s)', 'n_grids': 'Grid cells',
                            'lat_before': 'Latitude coef. before', 'p_before': 'P (before)',
                            'lat_after': 'Latitude coef. after', 'p_after': 'P (after)',
                            'med_coef': 'Mediator coef.', 'med_p': 'Mediator P',
                            'vif_lat': 'VIF (latitude)', 'vif_max': 'VIF (max)'}).drop(columns=['habitat'])
s11a = s11a[['Habitat', 'Mediator(s)', 'Grid cells', 'Latitude coef. before', 'P (before)',
             'Latitude coef. after', 'P (after)', 'Mediator coef.', 'Mediator P',
             'VIF (latitude)', 'VIF (max)']]
s11b = pd.DataFrame({
    'Case': boot['case'], 'Grid cells': boot.n,
    'Total effect (10\u00b0\u201350\u00b0)': boot.total_10v50.round(3),
    'Indirect effect (95% CI)': [ci_hu(*r) for r in boot[['indirect','IE_lo','IE_hi']].itertuples(index=False)],
    'Direct effect': boot.direct.round(3),
    'Linear a\u00d7b (95% CI)': [ci_hu(*r) for r in boot[['lin_ab','lin_lo','lin_hi']].itertuples(index=False)]})
sheets['Table S11'] = blocks_sheet([
    ('A. Model sequences: latitude coefficient before and after adding each candidate mediator (OLS, grid level)', s11a),
    ('B. Bootstrap indirect effects on the 10\u00b0/50\u00b0 log-richness contrast (B = 500, grid resampling)', s11b)])
legends.append(('Table S11', 'Environmental mediation. (A) Grid-level OLS of log richness on |latitude| with sequencing-effort and technology covariates, before and after adding each candidate mediator; the wastewater development model uses grid population and GDP per capita without effort/technology covariates (the manuscript specification), and the variant adding them is shown to document specification sensitivity. Quadratic pH terms inflate VIF by construction; VIF (latitude) is the relevant column. (B) Nonlinear-aware bootstrap indirect effects (IE) on the 10\u00b0-vs.-50\u00b0 contrast, with the linear a\u00d7b product estimator for comparison. Mediation is statistical, not causal.'))

# ---------- S12/S13: phyla ----------
phy = pd.read_csv(f'{REV}/p17_phylum_drivers_cleaned.csv')
s12 = pd.DataFrame({
    'Phylum': phy.phylum, 'Domain': phy.domain, 'Grid cells present': phy.n_grids_present,
    'Spearman \u03c1 vs. |latitude|': phy.spearman_rho.round(3),
    'P': phy.P.map(lambda x: f'{x:.3g}'), 'P (BH-FDR)': phy.P_fdr.map(lambda x: f'{x:.3g}'),
    'Partial \u03c1 (effort-controlled)': phy.partial_r_effort.round(3),
    'Median richness, tropical grids': phy.median_tropical, 'Median richness, high-latitude grids': phy.median_highlat})
sheets['Table S12'] = s12
legends.append(('Table S12', 'Phylum-level drivers of the natural-soil reverse gradient (658 grid cells; grid medians of per-sample phylum OTU richness). 53 prokaryotic phyla present in \u2265 30 grid cells were tested; 33 are significant after BH-FDR control, 30 of them positive. Eukaryotic phyla (including Chordata, Streptophyta, and plastid assignments) and the unlabeled "Bacteria" row of the previous version were removed. Legacy phylum names in the OTU catalog are mapped to current names in Fig. S1. The 658-cell phylum grid table is a strict superset of the 612 main-analysis cells (built from the dedicated natural-soil extraction); restricting the analysis to the 612 main-analysis cells leaves all 30 positive drivers FDR-significant with identical correlation signs.'))
zi = pd.read_csv(f'{REV}/p17_zero_inflation_sensitivity.csv')
s13 = pd.DataFrame({
    'Phylum': zi.phylum, 'Grid-level \u03c1': zi.rho_gridlevel.round(3), 'P (BH-FDR)': zi.P_fdr.map(lambda x: f'{x:.3g}'),
    'Detection-frequency \u03c1': zi.rho_detection.round(3), 'Detection P (BH-FDR)': zi.p_det_fdr.map(lambda x: f'{x:.3g}'),
    'Conditional-on-presence \u03c1': zi.rho_cond_presence.round(3), 'Conditional P': zi.p_cond.map(lambda x: f'{x:.3g}')})
sheets['Table S13'] = s13
legends.append(('Table S13', 'Zero-inflation sensitivity for the phylum analysis. Detection frequency (fraction of samples per grid with \u2265 1 read of the phylum) reproduces the latitudinal trend for 28 of 30 positive drivers (FDR < 0.05), while conditional-on-presence abundance trends are weak (median \u03c1 = 0.04): the pattern is occurrence-driven, not an upper-tail artifact of richness estimation.'))

# ---------- S14: sensitivity suite (old S7 + new NH/SH/WGS with CIs) ----------
s7old = old.parse('Table S7')
rows = []
for _, r in s7old.iterrows():
    h = r['Habitat']
    for variant, ncol, rcol in [('2\u00b0 grid', 'n_grid2deg', 'ratio_grid2deg'),
                                ('Hill q=1 (exp. Shannon)', 'n_hill_q1', 'ratio_hill_q1'),
                                ('Tier-1 blacklist', 'n_tier1', 'ratio_tier1'),
                                ('Amplicon only', 'n_amplicon', 'ratio_amplicon')]:
        if pd.notna(r[rcol]):
            rows.append((PRETTY.get(h, h), variant, int(r[ncol]), round(float(r[rcol]), 2), '', ''))
for f, variant in [(f'{REV}/sens_nh_ratios.csv', 'Northern Hemisphere only'),
                   (f'{REV}/sens_sh_ratios.csv', 'Southern Hemisphere only'),
                   (f'{REV}/sens_wgs_ratios.csv', 'WGS only')]:
    d = pd.read_csv(f)
    for _, r in d.iterrows():
        rows.append((PRETTY.get(r['habitat'], r['habitat']), variant, int(r['n_grids']),
                     round(r['ratio'], 2), round(r['lo'], 2), round(r['hi'], 2)))
s14 = pd.DataFrame(rows, columns=['Habitat', 'Variant', 'Grid cells', 'Ratio 10\u00b0/50\u00b0', 'CI lower', 'CI upper'])
sheets['Table S14'] = s14
legends.append(('Table S14', 'Sensitivity of gradient ratios to analytical choices. Legacy variants (2\u00b0 grid, Hill q=1, tier-1 blacklist, amplicon-only) are point estimates from the original sensitivity suite; Northern-Hemisphere-only, Southern-Hemisphere-only, and WGS-only variants were recomputed with posterior-simulation 95% CIs for this revision. WGS-only estimates are imprecise (43\u2013268 grid cells) and all non-significant; the human-gut WGS interval (0.93\u20132.75) excludes the main estimate (0.78), a power-depleted comparison we flag rather than interpret. Southern-Hemisphere coverage is thin (4 habitats estimable).'))

# ---------- S15: TOST (old S6) ----------
s15 = old.parse('Table S6')
sheets['Table S15'] = s15
legends.append(('Table S15', 'Host-thermoregulation test (endotherm vs. ectotherm gut-community gradients; 196 vs. 108 host species). The equivalence test is underpowered (TOST P = 0.98; minimum detectable effect at 80% power = 0.22 log units, larger than the observed CI), so we report no detected difference rather than evidence of no difference; thermoregulation is also confounded with aquatic vs. terrestrial lifestyle.'))

# ---------- S16: habitat mapping (old S8) ----------
s16 = old.parse('Table S8')
sheets['Table S16'] = s16
legends.append(('Table S16', 'Mapping from MicrobeAtlas environment annotation strings to the twelve habitat categories (66 annotation combinations, 1,636,100 sample pair-assignments in the full database; 360,868 assignments pass all analysis filters). Multi-label samples are counted once per relevant habitat but never twice within a habitat model.'))

# ---------- S17: filtering flowchart ----------
fc = pd.read_csv(f'{REV}/filtering_flowchart.csv')
fc['n_samples'] = fc['n_samples'].map(lambda x: f'{int(x):,}' if pd.notna(x) else '\u2014')
sheets['Table S17'] = fc.rename(columns={'step': 'Filter step', 'n_samples': 'Samples retained', 'note': 'Note'})
legends.append(('Table S17', 'Sample-selection funnel (see also Fig. S6).'))

# ---------- S18: environmental data sources ----------
s18 = pd.DataFrame({
    'Layer': ['BIO1 mean annual temperature; BIO4 temperature seasonality; BIO12 annual precipitation',
              'Sea-surface temperature; nitrate (surface, annual)',
              'Soil pH (0\u20135 cm); soil organic carbon (0\u20135 cm)',
              'GDP per capita (NY.GDP.PCAP.CD); population (SP.POP.TOTL); basic (SH.STA.BASS.ZS) and safely managed (SH.STA.SMSS.ZS) sanitation access',
              'Gridded 1\u00b0 population'],
    'Source': ['WorldClim v2.1', 'World Ocean Atlas 2023', 'SoilGrids v2.0 (ISRIC REST, queried per grid cell)',
               'World Bank World Development Indicators (most recent available year per country)',
               'GPW v4 (1\u00b0 aggregation)'],
    'Resolution / processing': ['10 arc-minute, 1970\u20132000 climatology, averaged to 1\u00b0 cells',
                                '1\u00b0 annual fields, surface layer; coastal gaps filled from adjacent cells',
                                'Grid-cell values queried via the ISRIC REST API',
                                'Country-level values assigned to grid cells by ISO3 code',
                                'Native 1\u00b0 grid']})
sheets['Table S18'] = s18
legends.append(('Table S18', 'Environmental data layers used in the mediation analyses.'))

# ---------- write ----------
leg = pd.DataFrame(legends, columns=['Table', 'Legend'])
with pd.ExcelWriter(OUT, engine='openpyxl') as w:
    leg.to_excel(w, sheet_name='Legends', index=False)
    for name, df in sheets.items():
        if df.attrs.get('block'):
            df.to_excel(w, sheet_name=name[:31], index=False, header=False)
        else:
            df.to_excel(w, sheet_name=name[:31], index=False)
print('saved', OUT, os.path.getsize(OUT), 'bytes;', len(sheets), 'tables')
print('sheets:', ', '.join(sheets))
