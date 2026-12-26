"""W12 (24 Dec 2026, W12_RULINGS.md section 7B): four label strings only, "Normal" -> "NDA" (no documented abnormality; data keys unchanged).
--- W9 header ---
W9 (W9_AUDIT_REVISION.md section 4): drawing only, no number changed. All text >= 8 pt at print size; Fig. 1 x label "Time from
half-height crossing (s)"; Fig. 2 Normal cloud: hexbin (B, C) and lower alpha (A); shorter legend.
--- W4 header ---
W4 (Chat 10): the two paper figures, redrawn exactly to W3_LOCK.md 2.3 from existing files. No new analysis.
Fig 1 (single column, ~2.4 in): median normalised breath by grade (A) and difference from Normal (B), time axis
  -0.5 to 2.3 s. Per-case templates = full_templates_v11.npz (Chat 6; identical to capnospiro.extract_case
  templates, checked live on 4 random cases, max diff 0.0), restricted to the 4,242 usable A3 adults.
Fig 2 (double column, ~2.5 in): three panels, shared y-axis S_IIIn 0-25 x10^-2 s^-1: (A) S_IIIn by grade, restrictive
  last; (B) men, (C) women: Normal 5th/50th/95th centile lines (capnospiro reference set v1.1) vs age, moderate+
  overlaid, flagged (above the 95th line) filled. ROC panel dropped (W3).
Palette as figures_A3.py (validated with dataviz validate_palette.js in Chat 8).
Usage: python figures_W4.py <full_cohort_features_A3.csv> <full_templates_v11.npz> <outdir>"""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from capnospiro.reference import centile_line, reference_set
from capnospiro.features import TPL, FS

F, TP, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; os.makedirs(OUT, exist_ok=True)
assert reference_set()['version'] == '1.1'
C = pd.read_csv(F); U = C[C.usable_primary & ~C.is_dev].copy()
MODP = ['Moderate', 'MixSev']
COL = dict(Normal='#666666', Mild='#84b9f3', Moderate='#257de0', MixSev='#0f4a96', Restrictive='#f47230')
LAB = dict(Normal='NDA', Mild='Mild obstr.', Moderate='Moderate obstr.', MixSev='Mixed/severe obstr.', Restrictive='Restrictive')
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
plt.rcParams.update({'font.size': 8, 'font.family': 'DejaVu Sans', 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6,
                     'ytick.major.width': 0.6, 'legend.frameon': False, 'savefig.dpi': 600, 'axes.spines.top': False,
                     'axes.spines.right': False, 'pdf.fonttype': 42, 'ps.fonttype': 42})
W1, W2 = 3.487, 7.16      # IEEE single / double column width (in)
LOG = {}


def save(fig, name, w, h):
    fig.set_size_inches(w, h)
    fig.savefig(f'{OUT}/{name}.pdf')          # fixed size (no tight bbox) so the LaTeX float size is known exactly
    fig.savefig(f'{OUT}/{name}.png', dpi=300)
    plt.close(fig)


# ------------------------------------------------------------------ Fig 1
Z = np.load(TP); T = pd.DataFrame(Z['tpl'].astype(float)); T['caseid'] = Z['ids'].astype(int)
T = T.merge(U[['caseid', 'grp']], on='caseid')
assert len(T) == len(U) and np.isfinite(T.iloc[:, :312].values).all()
t = (np.arange(312) + int(TPL[0] * FS)) / FS
keep = (t >= -0.5) & (t <= 2.3 + 1e-9)
med = {g: np.median(T[T.grp == g].iloc[:, :312].values, 0) for g in ['Normal', 'Mild', 'Moderate', 'MixSev', 'Restrictive']}
n = T.grp.value_counts().to_dict(); LOG['fig1_n'] = n
LOG['fig1_max_abs_diff_vs_normal_in_window'] = {g: round(float(np.max(np.abs((med[g] - med['Normal'])[keep]))), 4) for g in med if g != 'Normal'}
fig, ax = plt.subplots(2, 1, sharex=True, gridspec_kw=dict(height_ratios=[1.5, 1], hspace=0.10, left=0.19, right=0.98, top=0.98, bottom=0.165))
for g in ['Normal', 'Restrictive', 'Mild', 'Moderate', 'MixSev']:
    ls = '--' if g == 'Restrictive' else '-'
    ax[0].plot(t[keep], med[g][keep], color=COL[g], lw=1.2 if g != 'Normal' else 1.6, ls=ls, label=f'{LAB[g]} ({n[g]:,})')
    if g != 'Normal':
        ax[1].plot(t[keep], (med[g] - med['Normal'])[keep], color=COL[g], lw=1.2, ls=ls)
ax[1].axhline(0, color=COL['Normal'], lw=1.0)
ax[0].set_ylabel('CO$_2$ / plateau mean'); ax[1].set_ylabel('Diff. vs NDA', labelpad=2); ax[1].set_xlabel('Time from half-height crossing (s)')
ax[0].legend(loc='lower right', fontsize=8, handlelength=1.8, borderaxespad=0.0, labelspacing=0.12, borderpad=0.1, bbox_to_anchor=(1.0, 0.03))
for a in ax:
    a.grid(axis='y', color=GRID, lw=0.5); a.set_xlim(-0.5, 2.3)
ax[0].text(0.01, 0.97, 'A', transform=ax[0].transAxes, fontweight='bold', va='top')
ax[1].text(0.01, 0.95, 'B', transform=ax[1].transAxes, fontweight='bold', va='top')
save(fig, 'fig1_capnograms', W1, 2.391)

# ------------------------------------------------------------------ Fig 2
YMAX = 25
fig, ax = plt.subplots(1, 3, sharey=True, gridspec_kw=dict(width_ratios=[1.05, 1, 1], wspace=0.07, left=0.065, right=0.975, top=0.885, bottom=0.275))
a = ax[0]; order = ['Normal', 'Mild', 'Moderate', 'MixSev', 'Restrictive']
rng = np.random.default_rng(2027); med2 = {}
for i, g in enumerate(order):
    v = 100 * U[U.grp == g].SIIIn.dropna().values
    q = np.percentile(v, [25, 50, 75]); med2[g] = round(float(q[1]), 2)
    jit = rng.uniform(-0.28, 0.28, len(v))
    a.scatter(i + jit, v, s=1.0 if g == 'Normal' else 2.5, color=COL[g], alpha=0.12 if g == 'Normal' else 0.55, lw=0, rasterized=True)
    a.add_patch(plt.Rectangle((i - 0.32, q[0]), 0.64, q[2] - q[0], fill=False, ec=INK, lw=0.8))
    a.plot([i - 0.32, i + 0.32], [q[1]] * 2, color=INK, lw=1.5)
    a.text(i, YMAX + 0.4, f'{len(v):,}', ha='center', fontsize=8, color=INK2)
LOG['fig2A_median_SIIIn_x100'] = med2
a.set_xticks(range(5)); a.set_xticklabels(['NDA', 'Mild', 'Mod.', 'Mixed/\nsevere', 'Restr.'])
a.set_xlabel('Pulmonary-function grade'); a.set_xlim(-0.6, 4.6)
a.set_ylim(0, YMAX); a.set_ylabel('$S_{\\mathrm{IIIn}}$ (10$^{-2}$ s$^{-1}$)'); a.grid(axis='y', color=GRID, lw=0.5)
a.set_title('A  By grade (n per group)', fontsize=8, color=INK, loc='left', fontweight='bold', pad=11)
LOG['fig2_values_above_ymax'] = int((100 * U.SIIIn > YMAX).sum())
ages = np.linspace(18, 90, 200)
HEX = matplotlib.colors.LinearSegmentedColormap.from_list('hexgrey', ['#efefef', '#8c8c8c'])
for a, sx, name, lab in [(ax[1], 'M', 'Men', 'B'), (ax[2], 'F', 'Women', 'C')]:
    N = U[(U.grp == 'Normal') & (U.sex == sx)]; O = U[U.grp.isin(MODP) & (U.sex == sx)]
    a.hexbin(N.age, 100 * N.SIIIn, gridsize=(34, 17), extent=(18, 98, 0, YMAX), mincnt=1, cmap=HEX, vmin=0, vmax=30, lw=0.1, edgecolors='face', zorder=1)
    a.scatter([], [], s=22, marker='h', color=HEX(0.6), lw=0, label='NDA (density)')
    for q, lw, ls in [('0.05', 0.8, '--'), ('0.5', 1.1, '-'), ('0.95', 1.5, '-')]:
        a.plot(ages, [100 * centile_line(x, sx, q) for x in ages], color=INK, lw=lw, ls=ls)
        a.text(91, 100 * centile_line(90, sx, q), f'{int(float(q) * 100)}th', fontsize=8, va='center', color=INK)
    fl = O.SIIIn.values > np.array([centile_line(x, sx, '0.95') for x in O.age]) + 1e-9
    a.scatter(O.age[~fl], 100 * O.SIIIn[~fl], zorder=4, s=9, facecolor='white', edgecolor=COL['Moderate'], lw=0.8, label='Moderate+, not flagged')
    a.scatter(O.age[fl], 100 * O.SIIIn[fl], zorder=4, s=9, color=COL['MixSev'], edgecolor='white', lw=0.3, label='Moderate+, flagged')
    a.set_title(f'{lab}  {name}: {fl.sum()} of {len(O)} flagged', fontsize=8, color=INK, loc='left', fontweight='bold', pad=11)
    a.set_xlabel('Age (y)'); a.set_xlim(18, 101); a.set_xticks([20, 40, 60, 80]); a.grid(axis='y', color=GRID, lw=0.5); a.set_axisbelow(True)
    LOG[f'fig2_{name}_flagged'] = [int(fl.sum()), int(len(O))]; LOG[f'fig2_{name}_normal_n'] = int(len(N))
h, l = ax[1].get_legend_handles_labels()
fig.legend(h, l, loc='lower right', bbox_to_anchor=(0.985, 0.0), borderaxespad=0.1, ncol=3, fontsize=8, markerscale=1.3, handletextpad=0.2, columnspacing=1.0)
save(fig, 'fig2_grade_centiles', W2, 2.5)
json.dump(LOG, open(f'{OUT}/figures_W4_log.json', 'w'), indent=1)
print(json.dumps(LOG, indent=1))
