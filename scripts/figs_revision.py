#!/usr/bin/env python3
"""Revision figures for iMetaOmics Correspondence (IMO2-26-00458).
Fig 1: (a) global map (~half width, left) + (b) samples and (c) grid cells per
       habitat (stacked right, grouped free-living/engineered/plant/host),
       legend full width below the band, (d) 12-habitat GAM curves below.
Fig 2: robustness dumbbells (study RE, catalog bias) + limiting-factor
       covariance conceptual schematic (panel c, canonical ratios).
GA: map + unified 12-habitat curve panel (animal skin/surface curve darkened
    to ochre for legibility).
Font: Liberation Serif (Times New Roman metric-compatible); all fonts raised
~2 pt relative to the first submission.
"""
import sys
sys.path.insert(0, '/workspace/ldg')
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
import geopandas as gpd
from figstyle import HABITAT_COLORS, HABITAT_LABELS  # sets rcParams at import; override fonts below
matplotlib.rcParams['font.family'] = ['Liberation Serif', 'DejaVu Serif']
matplotlib.rcParams['svg.fonttype'] = 'none'
matplotlib.rcParams['savefig.dpi'] = 300

import os, shutil
REV = '/workspace/rev'
OUT_LOC = '/workspace/figures_corr'
OUT_MNT = '/mnt/results/figures_revision'
os.makedirs(OUT_LOC, exist_ok=True)
os.makedirs(OUT_MNT, exist_ok=True)

HAB_ORDER = ['soil_natural','soil_agricultural','freshwater','marine_planktonic','marine_sediment',
             'wastewater','urban_built','plant_rhizosphere','plant_phyllosphere','human_gut',
             'animal_gut','animal_skin']
HAB_SHORT = {'soil_natural':'Soil (natural)','soil_agricultural':'Soil (agricultural)',
             'freshwater':'Freshwater','marine_planktonic':'Marine planktonic',
             'marine_sediment':'Marine sediment','wastewater':'Wastewater',
             'urban_built':'Urban/built','plant_rhizosphere':'Rhizosphere',
             'plant_phyllosphere':'Phyllosphere','human_gut':'Human gut',
             'animal_gut':'Animal gut','animal_skin':'Animal skin/surface'}

gt   = pd.read_csv('/mnt/results/tables/grid_table.csv')
curv = pd.read_csv('/workspace/data/processed/gam_all_curves.csv')
p01  = pd.read_csv('/workspace/data/processed/p01_shape_classification.csv').set_index('habitat')
p02  = pd.read_csv('/workspace/data/processed/p02_gradient_metrics.csv').set_index('habitat')
sig_habs = [h for h in HAB_ORDER if p02.loc[h,'ratio_lo'] > 1 or p02.loc[h,'ratio_hi'] < 1]

land = gpd.read_file('/workspace/data/external/naturalearth/ne_110m_land.shp')

def save_pair(fig, name):
    fig.savefig(f'{OUT_LOC}/{name}.png')
    fig.savefig(f'{OUT_LOC}/{name}.svg')
    plt.close(fig)
    for ext in ('png', 'svg'):
        dst = f'{OUT_MNT}/{name}.{ext}'
        if os.path.exists(dst):
            os.remove(dst)
        shutil.copy(f'{OUT_LOC}/{name}.{ext}', dst)
    print(name, 'saved')

# ---------------- Figure 1 ----------------
# Top band: map (panel a) on the left (~half width, equal aspect), panels b
# (samples per habitat) and c (grid cells per habitat) stacked on the right as
# horizontal log-scale bars grouped free-living / engineered / plant / host.
# Habitat legend spans the full width below the band; the 3x4 curve grid
# (panel d) fills the width below. All fonts raised ~2 pt vs. the first
# submission for readability.
FW, FH = 11.7, 12.2
fig = plt.figure(figsize=(FW, FH))

# map: equal aspect (2:1 extent), vertically centered in the top band
map_w = 0.500
map_h = map_w * FW * 0.5 / FH
map_cy = 0.5 * (0.982 + 0.642)
axm = fig.add_axes([0.025, map_cy - map_h / 2, map_w, map_h])
land.plot(ax=axm, color='#EBEBE4', edgecolor='none', zorder=0)
for h in HAB_ORDER:
    d = gt[gt.habitat == h]
    axm.scatter(d.glon + 0.5, d.glat + 0.5, s=4, color=HABITAT_COLORS[h],
                alpha=0.75, linewidths=0, zorder=2, label=HAB_SHORT[h])
axm.set_xlim(-180, 180); axm.set_ylim(-90, 90)
axm.set_aspect('equal')
axm.set_xticks([]); axm.set_yticks([])
for s in axm.spines.values(): s.set_visible(False)

# panels b, c: stacked horizontal bar charts on the right (quantity in the
# title, so no xlabel competes with the full-width legend below)
BX, BW, BH = 0.665, 0.310, 0.142
samp = gt.groupby('habitat').n_samples.sum().reindex(HAB_ORDER)
grid = gt.groupby('habitat').size().reindex(HAB_ORDER)

def bar_panel(ax, vals, xlim, title):
    y = np.arange(len(HAB_ORDER))
    ax.barh(y, vals.values, color=[HABITAT_COLORS[h] for h in HAB_ORDER], height=0.68)
    for yy in (4.5, 6.5, 8.5):   # group separators: free-living | engineered | plant | host
        ax.axhline(yy, color='#CCCCCC', lw=0.7, zorder=0)
    ax.set_yticks(y); ax.set_yticklabels([HAB_SHORT[h] for h in HAB_ORDER], fontsize=10.5)
    ax.invert_yaxis()
    ax.set_xscale('log'); ax.set_xlim(*xlim)
    ax.set_title(title, fontsize=12, loc='left', pad=4)
    ax.tick_params(axis='x', labelsize=9.2, length=2.5)
    ax.tick_params(axis='y', length=0)
    for i, v in enumerate(vals.values):
        ax.text(v * 1.15, i, f'{v:,}', va='center', fontsize=9.5)
    for s in ['top', 'right']: ax.spines[s].set_visible(False)

axb = fig.add_axes([BX, 0.826, BW, BH])
bar_panel(axb, samp, (2e3, 8e5), 'Samples per habitat (log scale)')
axc = fig.add_axes([BX, 0.642, BW, BH])
bar_panel(axc, grid, (40, 6e3), 'Grid cells per habitat (log scale)')

# habitat legend: full width below the top band
handles, labels = axm.get_legend_handles_labels()
fig.legend(handles, labels, loc='upper center',
           bbox_to_anchor=(0.5, 0.606), ncol=6, fontsize=10.0,
           frameon=False, markerscale=2.2, handletextpad=0.35, columnspacing=0.9,
           borderaxespad=0.0)

# curve grid (panel d)
g_top = 0.560
gsb = fig.add_gridspec(3, 4, left=0.045, right=0.975, top=g_top, bottom=0.045,
                       hspace=0.45, wspace=0.38)
for i, h in enumerate(HAB_ORDER):
    ax = fig.add_subplot(gsb[i // 4, i % 4])
    c = curv[curv.habitat == h]
    lo, hi = p01.loc[h, 'obs_lo'], p01.loc[h, 'obs_hi']
    c = c[(c.lat_abs >= lo) & (c.lat_abs <= hi)]
    y, ylo, yhi = np.exp(c.fit), np.exp(c.fit - 1.96 * c.se), np.exp(c.fit + 1.96 * c.se)
    sig = h in sig_habs
    col = HABITAT_COLORS[h] if sig else '#888888'
    ax.fill_between(c.lat_abs, ylo, yhi, color=col, alpha=0.18, linewidth=0)
    ax.plot(c.lat_abs, y, color=col, lw=1.8 if sig else 1.4,
            ls='-' if sig else (0, (4, 2)))
    r, rl, rh_ = p02.loc[h, 'ratio_10v50'], p02.loc[h, 'ratio_lo'], p02.loc[h, 'ratio_hi']
    txt = f'{r:.2f} ({rl:.2f}\u2013{rh_:.2f})' + ('' if sig else ' n.s.')
    ax.set_title(HAB_SHORT[h], fontsize=10.6, pad=1.5)
    ax.text(0.97, 0.95, txt, transform=ax.transAxes, ha='right', va='top', fontsize=9.6,
            color='#222222' if sig else '#777777')
    ax.tick_params(labelsize=9.2, length=2.5)
    ax.set_xlim(lo, hi)
    if i % 4 == 0: ax.set_ylabel('Fitted richness', fontsize=10)
    if i // 4 == 2: ax.set_xlabel('Absolute latitude (\u00b0)', fontsize=10)
    for s in ['top','right']: ax.spines[s].set_visible(False)

fig.text(0.012, 0.968, 'a', fontsize=13, fontweight='bold')
fig.text(BX - 0.018, 0.972, 'b', fontsize=13, fontweight='bold')
fig.text(BX - 0.018, 0.788, 'c', fontsize=13, fontweight='bold')
fig.text(0.012, g_top + 0.008, 'd', fontsize=13, fontweight='bold')
save_pair(fig, 'fig1_habitat_ldgs')
print('fig1 done; significant habitats:', sig_habs)

# ---------------- Figure 2 ----------------
sre = pd.read_csv(f'{REV}/study_re_diagnostics.csv').set_index('habitat')
cat = pd.read_csv(f'{REV}/catalog_bias_ci.csv').set_index('habitat')

fig = plt.figure(figsize=(11.7, 10.8))

def dumbbell(ax, df, base_cols, adj_cols, title):
    ys = np.arange(len(HAB_ORDER))[::-1]
    for y, h in zip(ys, HAB_ORDER):
        if h not in df.index: continue
        r = df.loc[h]
        ax.plot([r[base_cols[1]], r[base_cols[2]]], [y, y], color='#BBBBBB', lw=1.0, zorder=1)
        ax.plot([r[adj_cols[1]], r[adj_cols[2]]], [y, y], color='#4C72B0', lw=1.6, zorder=2)
        ax.scatter([r[base_cols[0]]], [y], s=26, color='#BBBBBB', zorder=3)
        ax.scatter([r[adj_cols[0]]], [y], s=30, color='#4C72B0', zorder=4)
    ax.axvline(1, color='#444444', ls=(0, (3, 3)), lw=0.9)
    ax.set_xscale('log')
    ax.set_xticks([0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(['0.25', '0.5', '1', '2', '4'], fontsize=10)
    ax.set_yticks(ys); ax.set_yticklabels([HAB_SHORT[h] for h in HAB_ORDER], fontsize=10.4)
    ax.set_title(title, fontsize=11.5, loc='left', pad=3)
    ax.set_xlim(0.2, 8)
    for s in ['top','right']: ax.spines[s].set_visible(False)
    ax.tick_params(length=2.5)

axa = fig.add_axes([0.135, 0.685, 0.345, 0.235])
dumbbell(axa, sre, ('ratio0','r0_lo','r0_hi'), ('ratio1','r1_lo','r1_hi'),
         'a  Study-composition adjustment')
axa.set_xlabel('Richness ratio, 10\u00b0 vs. 50\u00b0 |latitude|', fontsize=10.4)

axb = fig.add_axes([0.585, 0.685, 0.345, 0.235])
dumbbell(axb, cat, ('ratio_base','base_lo','base_hi'), ('ratio_adj','adj_lo','adj_hi'),
         'b  Reference-catalog bias adjustment')
axb.set_yticklabels([])
axb.set_xlabel('Richness ratio, 10\u00b0 vs. 50\u00b0 |latitude|', fontsize=10.4)

_handles = [Line2D([0], [0], color='#BBBBBB', lw=1.2, marker='o', markersize=5, label='unadjusted'),
            Line2D([0], [0], color='#4C72B0', lw=1.8, marker='o', markersize=5,
                   label='adjusted (lines: 95% CI)')]
fig.legend(handles=_handles, loc='center', bbox_to_anchor=(0.53, 0.642),
           ncol=2, frameon=False, fontsize=10.2, handletextpad=0.5, columnspacing=1.4)

# --- panel c: limiting-factor covariance conceptual schematic ---
axc = fig.add_axes([0.02, 0.024, 0.96, 0.545])
axc.set_xlim(0, 1); axc.set_ylim(0, 1); axc.axis('off')
fig.text(0.02, 0.578, 'c  Limiting-factor covariance: each supported gradient tracks its habitat\u2019s limiting factor',
         fontsize=11.5)

def darken(hexc, f=0.62):
    hexc = hexc.lstrip('#')
    r, g, b = (int(hexc[i:i+2], 16) / 255 for i in (0, 2, 4))
    return (r * f, g * f, b * f)

# rows: (habitat label, factor line, box color, mediation-consistent?, proxy title,
#        proxy shape, observed shape, observed label)
ROWS = [
    ('Marine planktonic', 'thermal energy (sea-surface temperature)', HABITAT_COLORS['marine_planktonic'], True,
     'Temperature', 'decline', 'decline', 'classic decline\n(1.33\u00d7)'),
    ('Freshwater', 'unresolved (not temperature)', '#5BA4C4', False,
     'Climate (temp., seasonality)', 'decline', 'decline', 'classic decline\n(1.73\u00d7)'),
    ('Wastewater', 'sanitation and development', HABITAT_COLORS['wastewater'], True,
     'Human development', 'devwiggle', 'decline', 'classic decline\n(1.79\u00d7)'),
    ('Natural soil', 'unresolved (not pH, SOC, or climate)', HABITAT_COLORS['soil_natural'], False,
     'Soil pH', 'hump', 'rise', 'reverse increase\n(0.40\u00d7)'),
    ('Plant rhizosphere', 'temperature seasonality (BIO4)', HABITAT_COLORS['plant_rhizosphere'], True,
     'Temperature seasonality', 'rise', 'hump', 'mid-latitude peak\n(0.23\u00d7)'),
    ('Host-associated (gut, skin)', 'host buffering (decoupled)', '#4A4A68', False,
     'Host-internal environment', 'flat', 'flat', 'flat / weak\n(0.78\u20131.07\u00d7)'),
]
row_y = [0.855, 0.720, 0.585, 0.450, 0.315, 0.180]
BOX_X, BOX_W, BOX_H = 0.400, 0.270, 0.098
PX0, PW = 0.052, 0.128          # proxy curve cell
OX0, OW = 0.648, 0.118          # observed curve cell
LBL_X = 0.786                   # direction label
CH = 0.052                      # mini-curve cell half-height*2

def shape_y(kind, xs):
    if kind == 'decline':   return 0.85 - 0.70 * xs
    if kind == 'rise':      return 0.15 + 0.70 * xs
    if kind == 'hump':      return 0.12 + 0.78 * np.exp(-((xs - 0.42) / 0.26) ** 2)
    if kind == 'devwiggle': return 0.72 - 0.42 * xs + 0.13 * np.sin(4 * np.pi * xs)
    if kind == 'flat':      return 0.50 + 0.04 * np.sin(2 * np.pi * xs)
    raise ValueError(kind)

def mini_curve(axc, x0, yc, w, h, kind, color, supported, yticks=('High', 'Low'),
               show_xticks=False):
    y0 = yc - h / 2
    axc.plot([x0, x0], [y0, y0 + h], color='#444444', lw=0.8, transform=axc.transAxes, clip_on=False)
    axc.plot([x0, x0 + w], [y0, y0], color='#444444', lw=0.8, transform=axc.transAxes, clip_on=False)
    xs = np.linspace(0, 1, 120)
    axc.plot(x0 + xs * w, y0 + shape_y(kind, xs) * h, color=color,
             lw=2.0 if supported else 1.6, ls='-' if supported else (0, (4, 2)),
             transform=axc.transAxes, clip_on=False)
    if yticks[0]:
        axc.text(x0 - 0.007, y0 + h, yticks[0], transform=axc.transAxes, ha='right', va='center',
                 fontsize=8.6, color='#555555')
        axc.text(x0 - 0.007, y0, yticks[1], transform=axc.transAxes, ha='right', va='center',
                 fontsize=8.6, color='#555555')
    if show_xticks:
        axc.text(x0, y0 - 0.022, '0\u00b0', transform=axc.transAxes, ha='center', va='top',
                 fontsize=8.6, color='#555555')
        axc.text(x0 + w, y0 - 0.022, '90\u00b0', transform=axc.transAxes, ha='center', va='top',
                 fontsize=8.6, color='#555555')

def arrow(axc, x_from, x_to, y, color, supported):
    axc.annotate('', xy=(x_to, y), xytext=(x_from, y),
                 xycoords='axes fraction', textcoords='axes fraction',
                 arrowprops=dict(arrowstyle='-|>', color=color, lw=2.0 if supported else 1.7,
                                 linestyle='-' if supported else (0, (5, 3)),
                                 mutation_scale=14))

# column headers
for x, t in ((PX0 + PW / 2, 'Latitude proxy (schematic)'),
             (BOX_X, 'Habitat limiting factor'),
             (OX0 + OW / 2 + 0.02, 'Observed gradient')):
    axc.text(x, 0.955, t, transform=axc.transAxes, ha='center', va='center',
             fontsize=11.2, fontweight='bold')
axc.text(OX0 + OW / 2 + 0.02, 0.928, '(diversity vs. |latitude|, schematic)', transform=axc.transAxes,
         ha='center', va='center', fontsize=9.2, color='#555555')

for i, ((hab, factor, col, ok, ptitle, pshape, oshape, olbl), yc) in enumerate(zip(ROWS, row_y)):
    dc = darken(col)
    last = (i == len(ROWS) - 1)
    # proxy mini curve + title (title above its own curve)
    axc.text(PX0 + PW / 2, yc + CH / 2 + 0.016, ptitle, transform=axc.transAxes,
             ha='center', va='bottom', fontsize=9.8, color='#333333')
    yticks = ('Neutral', 'Acidic') if pshape == 'hump' else ('High', 'Low')
    mini_curve(axc, PX0, yc, PW, CH, pshape, col, ok, yticks=yticks, show_xticks=last)
    # arrows proxy -> box -> observed
    arrow(axc, PX0 + PW + 0.012, BOX_X - BOX_W / 2 - 0.012, yc, col, ok)
    arrow(axc, BOX_X + BOX_W / 2 + 0.012, OX0 - 0.014, yc, col, ok)
    # habitat box
    box = FancyBboxPatch((BOX_X - BOX_W / 2, yc - BOX_H / 2), BOX_W, BOX_H,
                         boxstyle='round,pad=0.004,rounding_size=0.014',
                         transform=axc.transAxes, facecolor=col, alpha=0.16,
                         edgecolor=col, lw=2.0 if ok else 1.7,
                         linestyle='-' if ok else (0, (5, 3)), zorder=3)
    axc.add_patch(box)
    axc.text(BOX_X, yc + 0.019, hab, transform=axc.transAxes, ha='center', va='center',
             fontsize=11.4, fontweight='bold', color=dc, zorder=4)
    axc.text(BOX_X, yc - 0.021, factor, transform=axc.transAxes, ha='center', va='center',
             fontsize=10.0, color='#333333', zorder=4)
    # observed mini curve + direction label
    mini_curve(axc, OX0, yc, OW, CH, oshape, col, ok, yticks=('', ''), show_xticks=last)
    axc.text(LBL_X, yc, olbl, transform=axc.transAxes, ha='left', va='center',
             fontsize=10.6, color='#222222')

# legend bar
leg = FancyBboxPatch((0.045, 0.012), 0.91, 0.068, boxstyle='round,pad=0.004,rounding_size=0.010',
                     transform=axc.transAxes, facecolor='#FAFAF7', edgecolor='#BBBBBB', lw=0.9)
axc.add_patch(leg)
arrow(axc, 0.075, 0.115, 0.046, '#555555', True)
axc.text(0.125, 0.046, 'Solid arrows and box borders: statistically mediation-consistent',
         transform=axc.transAxes, ha='left', va='center', fontsize=10.2, color='#333333')
arrow(axc, 0.545, 0.585, 0.046, '#555555', False)
axc.text(0.595, 0.046, 'Dashed arrows and borders: open or buffered systems',
         transform=axc.transAxes, ha='left', va='center', fontsize=10.2, color='#333333')

save_pair(fig, 'fig2_robustness_framework')
print('fig2 done')

# ---------------- Graphical abstract (portrait) ----------------
GA_COL = dict(HABITAT_COLORS)
GA_COL['animal_skin'] = '#B8860B'   # ochre: faint yellow dashed curve darkened for legibility

fig = plt.figure(figsize=(5.2, 6.9))
gs = fig.add_gridspec(2, 1, height_ratios=[1, 1.15], hspace=0.45, left=0.10, right=0.97, top=0.965, bottom=0.09)
axm = fig.add_subplot(gs[0])
land.plot(ax=axm, color='#EFEFE8', edgecolor='none', zorder=0)
for h in HAB_ORDER:
    d = gt[gt.habitat == h]
    axm.scatter(d.glon + 0.5, d.glat + 0.5, s=2.2, color=GA_COL[h], alpha=0.7, linewidths=0)
axm.set_xlim(-180, 180); axm.set_ylim(-90, 90); axm.set_xticks([]); axm.set_yticks([])
axm.set_aspect('equal')
for s in axm.spines.values(): s.set_visible(False)
axm.set_title('1,039,362 microbiomes, one pipeline, 12 habitats', fontsize=11.5, pad=2)

axl = fig.add_subplot(gs[1])
for h in HAB_ORDER:
    c = curv[curv.habitat == h]
    lo, hi = p01.loc[h, 'obs_lo'], p01.loc[h, 'obs_hi']
    c = c[(c.lat_abs >= lo) & (c.lat_abs <= hi)]
    y = np.exp(c.fit); y = y / y.max()
    sig = h in sig_habs
    axl.plot(c.lat_abs, y, color=GA_COL[h], lw=2.0 if sig else 1.3,
             ls='-' if sig else (0, (4, 2)),
             label=HAB_SHORT[h] + ('' if sig else ' (n.s.)'))
axl.set_xlabel('Absolute latitude (\u00b0)', fontsize=11)
axl.set_ylabel('Relative richness', fontsize=11)
axl.tick_params(labelsize=10)
for s in ['top','right']: axl.spines[s].set_visible(False)
axl.set_title('Latitudinal diversity gradients are habitat-specific', fontsize=11.5, pad=3)
# legend in the gap between map and curve panels, anchored just below the map
fig.canvas.draw()
_handles, _labels = axl.get_legend_handles_labels()
fig.legend(_handles, _labels, loc='upper center',
           bbox_to_anchor=(0.5, axm.get_position().y0 - 0.030),
           fontsize=9.0, ncol=3, frameon=False, handlelength=1.3,
           handletextpad=0.35, labelspacing=0.3, columnspacing=0.6)
save_pair(fig, 'graphical_abstract_v2')
print('GA done')
