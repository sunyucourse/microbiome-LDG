#!/usr/bin/env python3
"""Revision supplementary figures:
S1 (new numbering): phylum-level drivers of the natural-soil reverse LDG (cleaned 53-phylum table).
S5: per-sample mapped-read fraction by habitat + its latitudinal trend (reference-catalog bias).
Font: Liberation Serif (override after figstyle import).
"""
import sys
sys.path.insert(0, '/workspace/ldg')
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from figstyle import HABITAT_COLORS
matplotlib.rcParams['font.family'] = ['Liberation Serif', 'DejaVu Serif']
matplotlib.rcParams['svg.fonttype'] = 'none'
matplotlib.rcParams['savefig.dpi'] = 300
from scipy import stats

OUT = '/workspace/figures_corr'
import os; os.makedirs(OUT, exist_ok=True)

HAB_ORDER = ['soil_natural','soil_agricultural','freshwater','marine_planktonic','marine_sediment',
             'wastewater','urban_built','plant_rhizosphere','plant_phyllosphere','human_gut',
             'animal_gut','animal_skin']
HAB_SHORT = {'soil_natural':'Soil (natural)','soil_agricultural':'Soil (agricultural)',
             'freshwater':'Freshwater','marine_planktonic':'Marine planktonic',
             'marine_sediment':'Marine sediment','wastewater':'Wastewater',
             'urban_built':'Urban/built','plant_rhizosphere':'Rhizosphere',
             'plant_phyllosphere':'Phyllosphere','human_gut':'Human gut',
             'animal_gut':'Animal gut','animal_skin':'Animal skin/surface'}

# ---------------- Fig S1: phylum drivers (cleaned) ----------------
d = pd.read_csv('/workspace/rev/p17_phylum_drivers_cleaned.csv')
zi = pd.read_csv('/workspace/rev/p17_zero_inflation_sensitivity.csv').set_index('phylum')
gr = pd.read_csv('/mnt/shared-workspace/shared/p17_soil_grid_phylum_richness.csv', index_col=0)

SHORT = {'Bacteria;Verrucomicrobia':'Verrucomicrobiota','Bacteria;Acidobacteria':'Acidobacteriota',
         'Bacteria;Planctomycetes':'Planctomycetota','Bacteria;Actinobacteria':'Actinomycetota',
         'Bacteria;Proteobacteria':'Pseudomonadota','Bacteria;Bacteroidetes':'Bacteroidota',
         'Bacteria;Firmicutes':'Bacillota','Bacteria;Chloroflexi':'Chloroflexota',
         'Bacteria;Gemmatimonadetes':'Gemmatimonadota','Bacteria;Cyanobacteria':'Cyanobacteriota',
         'Bacteria;Nitrospirae':'Nitrospirota','Archaea;Thaumarchaeota':'Thermoproteota',
         'Bacteria;Armatimonadetes':'Armatimonadota','Bacteria;Elusimicrobia':'Elusimicrobiota',
         'Bacteria;Fibrobacteres':'Fibrobacterota','Bacteria;Fusobacteria':'Fusobacteriota',
         'Bacteria;Deinococcus-Thermus':'Deinococcota',
         'Bacteria;Candidatus Saccharibacteria':'Ca. Saccharibacteria'}
def short(p):
    if p in SHORT: return SHORT[p]
    return p.split(';')[-1] if ';' in p else p

maj = d[d.n_grids_present >= 300].sort_values('spearman_rho', ascending=True).reset_index(drop=True)
print('major phyla (>=300 grids):', len(maj))

fig, (axa, axb) = plt.subplots(1, 2, figsize=(10.5, 5.6), gridspec_kw={'width_ratios':[1.15,1]})
y = np.arange(len(maj))
colors = ['#D55E00' if r > 0 else '#0072B2' for r in maj.spearman_rho]
axa.barh(y, maj.spearman_rho, color=colors, height=0.65)
labels = []
for p in maj.phylum:
    lab = short(p)
    if p in zi.index and zi.loc[p, 'p_det_fdr'] < 0.05:
        lab += ' \u2020'   # detection-frequency supported
    labels.append(lab)
axa.set_yticks(y); axa.set_yticklabels(labels, fontsize=8)
axa.axvline(0, color='black', lw=0.7)
axa.set_xlabel('Spearman \u03c1 (phylum OTU richness vs. |latitude|)', fontsize=9)
axa.set_title('a  Phylum-level drivers (present in \u2265 300 grid cells)', loc='left', fontsize=10)
for i, (r, pf) in enumerate(zip(maj.spearman_rho, maj.P_fdr)):
    star = '***' if pf < 1e-4 else ('**' if pf < 1e-3 else ('*' if pf < 0.05 else 'n.s.'))
    x = r + (0.012 if r > 0 else -0.012)
    axa.text(x, i, star, va='center', ha='left' if r > 0 else 'right', fontsize=7)
axa.set_xlim(-0.13, 0.49)

top2 = ['Bacteria;Acidobacteria', 'Bacteria;Verrucomicrobia']
for p, colr in zip(top2, ['#009E73', '#D55E00']):
    c = gr[gr[p] > 0]
    axb.scatter(c.alat, c[p], s=9, alpha=0.35, color=colr, rasterized=True)
    rho, pv = stats.spearmanr(gr.alat, gr[p])
    xs = np.linspace(0, 80, 50)
    b = np.polyfit(gr.alat, np.log1p(gr[p]), 1)
    axb.plot(xs, np.expm1(np.polyval(b, xs)), color=colr, lw=1.6,
             label=f'{short(p)} (\u03c1 = {rho:.2f})')
axb.set_xlabel('Absolute latitude (\u00b0)', fontsize=9)
axb.set_ylabel('OTU richness per grid (median sample)', fontsize=9)
axb.set_yscale('symlog', linthresh=1)
axb.legend(fontsize=8, frameon=False, loc='upper left')
axb.set_title('b  Top two drivers vs. latitude', loc='left', fontsize=10)
for ax in (axa, axb):
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout(rect=(0, 0.05, 1, 1))
fig.text(0.065, 0.018, '\u2020 latitudinal trend additionally supported by detection-frequency analysis (FDR < 0.05; Table S13).',
         fontsize=7.6, color='#555555')
fig.savefig(f'{OUT}/figS1_soil_drivers.png'); fig.savefig(f'{OUT}/figS1_soil_drivers.svg')
plt.close(fig)
print('figS1 (drivers) done')

# ---------------- Fig S5: mapped-read fraction ----------------
dist = pd.read_csv('/workspace/rev/mapping_rate_distribution.csv').set_index('habitat').reindex(HAB_ORDER)
base = pd.read_parquet('/workspace/rev/sample_level_base.parquet', columns=['habitat','mapped_frac'])
rng = np.random.default_rng(7)
samples = []
for h in HAB_ORDER:
    v = base.loc[base.habitat == h, 'mapped_frac'].to_numpy()
    v = v[np.isfinite(v)]
    take = min(4000, len(v))
    samples.append(rng.choice(v, take, replace=False))

fig, (axa, axb) = plt.subplots(1, 2, figsize=(10.5, 4.6), gridspec_kw={'width_ratios':[1.35,1]})
pos = np.arange(len(HAB_ORDER))[::-1]
parts = axa.violinplot(samples, positions=pos, vert=False, showextrema=False, widths=0.75)
for pc, h in zip(parts['bodies'], HAB_ORDER):
    pc.set_facecolor(HABITAT_COLORS[h]); pc.set_alpha(0.45); pc.set_edgecolor('none')
med = [dist.loc[h, 'mapped_median'] for h in HAB_ORDER]
p25 = [dist.loc[h, 'mapped_p25'] for h in HAB_ORDER]
p75 = [dist.loc[h, 'mapped_p75'] for h in HAB_ORDER]
axa.hlines(pos, p25, p75, color='black', lw=2.2, zorder=3)
axa.scatter(med, pos, color='black', s=14, zorder=4)
axa.set_yticks(pos); axa.set_yticklabels([HAB_SHORT[h] for h in HAB_ORDER], fontsize=8.4)
axa.set_xlabel('Per-sample mapped-read fraction', fontsize=9)
axa.set_xlim(0, 1)
axa.axvline(0.24, color='#888888', ls=(0,(3,3)), lw=0.9)
axa.text(0.245, pos[0]+0.62, 'overall median 0.24', fontsize=7.4, color='#555555')
axa.set_title('a  Distribution of mapped-read fraction', loc='left', fontsize=10)

rho = [dist.loc[h, 'rho_lat'] for h in HAB_ORDER]
pv  = [dist.loc[h, 'p_lat'] for h in HAB_ORDER]
cols = ['#0072B2' if (r > 0 and p < 0.05) else ('#D55E00' if p < 0.05 else '#999999') for r, p in zip(rho, pv)]
axb.barh(pos, rho, color=cols, height=0.62)
axb.set_yticks(pos); axb.set_yticklabels([])
axb.axvline(0, color='black', lw=0.7)
axb.set_xlabel('Spearman \u03c1 (mapped fraction vs. |latitude|)', fontsize=9)
axb.set_title('b  Catalog coverage improves with latitude', loc='left', fontsize=10)
for i, (r, p) in enumerate(zip(rho, pv)):
    star = '***' if p < 1e-4 else ('**' if p < 1e-3 else ('*' if p < 0.05 else 'n.s.'))
    x = r + (0.006 if r >= 0 else -0.006)
    axb.text(x, pos[i], star, va='center', ha='left' if r >= 0 else 'right', fontsize=7)
axb.set_xlim(-0.09, 0.19)
for ax in (axa, axb):
    for s in ('top','right'): ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(f'{OUT}/figS5_mapping_rate.png'); fig.savefig(f'{OUT}/figS5_mapping_rate.svg')
plt.close(fig)
print('figS5 (mapping rate) done; overall median mapped:',
      round(base.mapped_frac.median(), 4), 'unmapped 76%')
