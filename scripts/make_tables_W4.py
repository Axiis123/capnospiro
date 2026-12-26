"""W14 (25 Dec 2026, N31 ruling): wording only. Table II A heading and note a: "hash-locked" -> "self-locked", because the pilot's four
pass criteria were written down and dated before the pilot but were not in a hashed file. No number changed.
--- W12 header ---
W12 (24 Dec 2026, W12_RULINGS.md section 7A): labels only. The control group is "no documented abnormality" (NDA), the database value
"Normal" (data keys unchanged); "reference-equation z" -> "adjustment-equation z"; Table II D "Specificity" -> "NDA not flagged", with footnote e
(no-flag NPV, computed from the counts). The CSV labels follow. No number changed.
--- W9 header ---
W9 (W9_AUDIT_REVISION.md section 4): fourth argument = posthoc_w9_results.json. Table I row "PIP / PEEP, mbar"; Table II A "Re-sample";
Table II B row "Timing and PEEP in both models" replaces the settings-only row (kept in the CSV); footnote c. No other number changed.
--- W7 header ---
W7 (Chat 14, W7_RULINGS.md item 2): Table II C title -> "Grade and specificity control (full cohort)"; note -> "scores, no
model fitted to the outcome". Nothing else changed.
--- W5 header ---
W5 (Chat 12, W6_REVISIONS.md items 11, 18): Table II A title drops "confirmatory"; the thoracic row (robustness.6.2_thoracic)
is restored to Table II B (in_tex True). Nothing else changed.
--- W4 header ---
W4 (Chat 10): make_tables_A3.py trimmed to W3_LOCK.md 2.4. Every number is still read from the inputs; rows moved to the
text stay in the CSVs (column in_tex = False). Inputs: full_cohort_results_A3.json with the logistic-model rows filled (Chat 10).
Wording per W3: "pre-specified, hash-locked" ("self-locked" since 25 Dec, see header), "pulmonary-function grade". Footnote numbers (IQR, cross-fitted rate) read from inputs.
--- original header ---
Chat 8 (A3) copy of make_tables.py (Chat 7, sha256 af7c243b...0bf1). ONLY change: the sample-size labels and two footnote
numbers that were typed in for v1.0 are now read from the inputs (diff in tables_F_A3/README.txt).
W2 (Chat 7): paper Tables 1-2 as CSV and IEEE-template LaTeX. No new analyses: every number is read from
full_cohort_results.json / operating_point_results.json / full_cohort_features.csv, except the 7e/7f rows, which are
transcribed from IEEE2027.md sections 7e-7f (the pre-registered pilot and re-test records).
Usage: python make_tables_W4.py <dir with full_cohort_*.{json,csv}> <operating_point_results.json> <outdir> <posthoc_w9_results.json>"""
import json, sys, os
import numpy as np, pandas as pd

D, OPJ, OUT, PHJ = sys.argv[1:5]
PH = json.load(open(PHJ)); assert PH['status'] == 'ok' and PH['rule_branch'] in (1, 2)
os.makedirs(OUT, exist_ok=True)
J = json.load(open(D + 'full_cohort_results.json')); OP = json.load(open(OPJ))
C = pd.read_csv(D + 'full_cohort_features.csv'); U = C[C.usable_primary]
GROUPS = [('NDA', ['Normal']), ('Mild', ['Mild']), ('Moderate', ['Moderate']), ('Mixed/severe', ['MixSev']), ('Restrictive', ['Restrictive'])]
ELIG = {k: sum(v.values()) for k, v in J['exclusions_by_group'].items()}
M = '$-$'


def fmt(x, d):
    s = f'{x:.{d}f}'
    return s.replace('-', '−')


def tex(s):
    return s.replace('−', M).replace('%', r'\%')


# ---------------------------------------------------------------- Table 1
ROWS1 = [('Eligible, n', 'elig', None), ('Usable, n', 'n', None), ('Age, y', 'age', 0), ('\\quad IQR', 'age', -10),
         ('Male, \\%', 'male%', 0), ('Thoracic, \\%', 'thor%', 0),
         ('TV, mL/kg PBW', 'TVkg', 1), ('PIP / PEEP, mbar', 'PIP', 0),
         ('$S_{\\mathrm{IIIn}}$, $10^{-2}$\\,s$^{-1}$', 'SIIIn100', 1), ('\\quad IQR', 'SIIIn100', -1),
         ('$z_{S_{\\mathrm{IIIn}}}$', 'z_SIIIn', 2)]
t1_csv, t1_tex = [], []
for lab, col, d in ROWS1:
    cells = []
    for gname, gl in GROUPS:
        X = U[U.grp.isin(gl)].assign(SIIIn100=lambda x: 100 * x.SIIIn)
        if col == 'elig':
            cells.append(f'{ELIG[gl[0]]:,}'); continue
        if col == 'n':
            cells.append(f'{len(X):,}'); t1_csv.append(dict(row='n', group=gname, eligible=ELIG[gl[0]], usable=len(X))); continue
        if col.endswith('%'):
            v = 100 * (X.sex == 'M').mean() if col == 'male%' else 100 * (X.department == 'Thoracic surgery').mean()
            cells.append(f'{v:.0f}'); t1_csv.append(dict(row=col.replace('%', '_pct'), group=gname, pct=round(v, 1))); continue
        q = np.nanpercentile(X[col], [50, 25, 75])
        if d is not None and d < 0:
            dd = 0 if d == -10 else -d; cells.append(f'{fmt(q[1], dd)}, {fmt(q[2], dd)}'); continue
        cells.append(fmt(q[0], d))
        if col == 'PIP':
            pe = PH['A1_by_grade'][gl[0]]['PEEP']; cells[-1] += ' / ' + fmt(pe[0], 0)
            t1_csv.append(dict(row='PEEP', group=gname, median=pe[0], q25=pe[1], q75=pe[2], n_nonmissing=None))
        t1_csv.append(dict(row=col, group=gname, median=round(q[0], 4), q25=round(q[1], 4), q75=round(q[2], 4), n_nonmissing=int(X[col].notna().sum())))
    t1_tex.append(lab + ' & ' + ' & '.join(tex(c) for c in cells) + r' \\')
# rows removed from the tex (W3 2.4) stay in the CSV
for gname, gl in GROUPS:
    X = U[U.grp.isin(gl)]
    for col in ('bmi', 'RR', 'z_SIIIn'):
        q = np.nanpercentile(X[col], [50, 25, 75])
        t1_csv.append(dict(row=col + ('_iqr_row' if col == 'z_SIIIn' else ''), group=gname, median=round(q[0], 4), q25=round(q[1], 4), q75=round(q[2], 4), n_nonmissing=int(X[col].notna().sum()), in_tex=False))
RRMED = [np.nanmedian(U[U.grp.isin(gl)].RR) for _, gl in GROUPS]
assert all(PH['A1_by_grade'][gl[0]]['PEEP'][1:] == [0.0, 5.0] for _, gl in GROUPS)
RR_TXT = f'{min(RRMED):.0f}--{max(RRMED):.0f}' if round(min(RRMED)) != round(max(RRMED)) else f'{min(RRMED):.0f}'
pd.DataFrame(t1_csv).to_csv(OUT + '/Table1_cohort.csv', index=False)

T1 = r"""% Table 1 -- single column. Requires nothing beyond the IEEE template.
\begin{table}[t]
\caption{Cohort by preoperative pulmonary-function grade}
\label{tab:cohort}
\centering
\footnotesize
\setlength{\tabcolsep}{2.6pt}
\renewcommand{\arraystretch}{1.05}
\begin{tabular*}{\columnwidth}{@{\extracolsep{\fill}}lrrrrr@{}}
\hline
 & NDA & Mild & Mod. & Mixed/ & Restr. \\
 & & obstr. & obstr. & severe & \\
\hline
""" + '\n'.join(t1_tex) + r"""
\hline
\end{tabular*}\\[1pt]
\parbox{\columnwidth}{\scriptsize Usable adults; medians (IQR below). Ventilator values: window medians;
rate """ + RR_TXT + r"""\,min$^{-1}$ and PEEP IQR 0--5\,mbar in every group. PBW, predicted body weight.
$z_{S_{\mathrm{IIIn}}}$: adjustment-equation $z$ (NDA: 5-fold cross-fitted). NDA, no documented abnormality.}
\end{table}
"""
open(OUT + '/Table1_cohort.tex', 'w').write(T1)

# ---------------------------------------------------------------- Table 2
R = J['robustness']; MN = J['main']; LK = R['6.4_leakage']['models']
def ci(d, k='auc', dd=3):
    return f"{fmt(d[k], dd)} [{fmt(d['lo'], dd)}, {fmt(d['hi'], dd)}]"
def dl(d):
    return ('+' if d['delta'] >= 0 else '') + f"{fmt(d['delta'], 3)} [{fmt(d['lo'], 3)}, {fmt(d['hi'], 3)}]"
def pt(d): return fmt(d['auc'], 3)
def npn(p, n): return f'{p:,}/{n:,}'

csv2 = []
def add(section, analysis, n, in_tex=True, **cells):
    csv2.append(dict(section=section, analysis=analysis, n_pos_neg=n, in_tex=in_tex, **cells))

rows = []
# A. confirmatory (IEEE2027.md 7e, 7f)
rows.append(r'\multicolumn{7}{@{}l}{\textit{A. Moderate+ vs no documented abnormality (NDA): pre-specified, self-locked chain}}\\')
rows.append(r'Pilot (v1.1 block)$^{a}$ & 120/397 & 0.792 [0.742, 0.843] & -- & 0.800 & 0.879 & +0.078 [0.047, 0.114] \\')
rows.append(r'Re-sample (R1 block)$^{a}$ & 120/374 & 0.786 [0.733, 0.837] & 0.754 & 0.785 & 0.869 & +0.085 [0.049, 0.120] \\')
add('A', 'Pilot 7e (v1.1 block)', '120/397', SIIIn='0.792 [0.742, 0.843]', demographics='0.800', combined='0.879', delta='+0.078 [0.047, 0.114]', source='IEEE2027.md 7e')
add('A', 'Control re-sample 7f (R1 block)', '120/374', SIIIn='0.786 [0.733, 0.837]', z_SIIIn='0.754', demographics='0.785', combined='0.869', delta='+0.085 [0.049, 0.120]', source='IEEE2027.md 7f')
# B. full cohort + robustness
rows.append(r'\hline')
rows.append(r'\multicolumn{7}{@{}l}{\textit{B. Moderate+ vs NDA: full cohort (descriptive) and robustness}}\\')
def brow(lab, d, n=None, delta=True, csvlab=None, in_tex=True):
    n = n or npn(d['SIIIn']['n_pos'], d['SIIIn']['n_neg'])
    c = [ci(d['SIIIn']), pt(d['z_SIIIn']), pt(d['demographics']) if 'demographics' in d else '--',
         pt(d['combined']) if 'combined' in d else '--', dl(d['delta']) if delta and 'delta' in d else '--']
    if in_tex: rows.append(f'{lab} & {n} & ' + ' & '.join(tex(x) for x in c) + r' \\')
    add('B', csvlab or lab.replace('\\quad ', '').replace('$\\ge$', '>=').replace('$^{b}$', ''), n, in_tex=in_tex, SIIIn=c[0], z_SIIIn=c[1], demographics=c[2], combined=c[3], delta=c[4], source='full_cohort_results.json')
main = dict(SIIIn=MN['SIIIn'], z_SIIIn=MN['z_SIIIn'], demographics=MN['models']['demographics'], combined=MN['models']['combined'], delta=MN['delta_combined_minus_demo'])
NFULL = npn(MN['SIIIn']['n_pos'], MN['SIIIn']['n_neg'])
rows.append(f"\\textbf{{Full cohort}} & {NFULL} & {tex(ci(MN['SIIIn']))} & {pt(MN['z_SIIIn'])} & {pt(MN['models']['demographics'])} & {pt(MN['models']['combined'])} & {tex(dl(MN['delta_combined_minus_demo']))} \\\\")
add('B', 'Full cohort', NFULL, SIIIn=ci(MN['SIIIn']), z_SIIIn=ci(MN['z_SIIIn']), demographics=ci(MN['models']['demographics']),
    combined=ci(MN['models']['combined']), delta=dl(MN['delta_combined_minus_demo']), source='full_cohort_results.json main')
brow('\\quad Men', R['6.1_men']); brow('\\quad Women', R['6.1_women'])
brow('\\quad Thoracic surgery', R['6.2_thoracic']); brow('\\quad Non-thoracic surgery', R['6.2_non_thoracic'])
brow('\\quad Rate and TV/kg in NDA IQR$^{b}$', R['6.3_vent_within_normal_IQR'], csvlab='Ventilator RR and TV/kg within Normal IQR')
vrow = ['--', '--', pt(LK['DEM_VENT']), pt(LK['DEM_CAPR1_VENT']), dl(R['6.4_leakage']['delta_DEM_CAPR1_VENT_minus_DEM_VENT'])]
A3 = PH['A3_adjusted']; trow = ['--', pt(PH['A2_z_SIIIn_timing_PEEP']), pt(A3['base']), pt(A3['full']), dl(A3['delta'])]
rows.append(r'\quad Timing and PEEP in both models$^{c}$ & ' + NFULL + ' & ' + ' & '.join(tex(x) for x in trow) + r' \\')
add('B', 'Timing and PEEP (RR, TV/kg, ETCO2, Te, I:E, PEEP) in both models; z refitted', NFULL, z_SIIIn=ci(PH['A2_z_SIIIn_timing_PEEP']),
    demographics=ci(A3['base']), combined=ci(A3['full']), delta=trow[4], source='posthoc_w9_results.json')
add('B', 'Ventilator settings (RR, TV/kg, ETCO2) added to both models', NFULL, in_tex=False, demographics=vrow[2], combined=vrow[3], delta=vrow[4], source='6.4 leakage')
LKD = R['6.4_leakage']
add('B', 'Leakage: settings alone; demographics + settings vs demographics', NFULL, in_tex=False, demographics=ci(LKD['models']['DEM']), combined=ci(LKD['models']['DEM_VENT']),
    delta=dl(LKD['delta_DEM_VENT_minus_DEM']), SIIIn='settings alone ' + ci(LKD['models']['VENT']), source='6.4 leakage (slotLeak)')
brow('\\quad $\\ge$50 valid breaths', R['6.6_breaths_ge50'], in_tex=False); brow('\\quad PIP-stability rule removed', R['6.7_pip_rule_relaxed'], in_tex=False)
# C. severity and specificity control
rows.append(r'\hline')
rows.append(r'\multicolumn{7}{@{}l}{\textit{C. Grade and specificity control (full cohort)}}\\')
_n = lambda d: npn(d['n_pos'], d['n_neg'])
for lab, s, z, n in [('Mild vs NDA', J['mild_vs_normal']['SIIIn'], J['mild_vs_normal']['z_SIIIn'], _n(J['mild_vs_normal']['SIIIn'])),
                     ('Restrictive vs NDA', J['restrictive_control']['SIIIn_restrictive_vs_normal'], J['restrictive_control']['z_SIIIn_restrictive_vs_normal'], _n(J['restrictive_control']['SIIIn_restrictive_vs_normal'])),
                     ('Moderate+ vs Restrictive', J['restrictive_control']['SIIIn_modplus_vs_restrictive'], J['restrictive_control']['z_SIIIn_modplus_vs_restrictive'], _n(J['restrictive_control']['SIIIn_modplus_vs_restrictive']))]:
    keep = not lab.startswith('Moderate+')
    if keep: rows.append(f'{lab} & {n} & {tex(ci(s))} & {tex(ci(z))} & \\multicolumn{{3}}{{c}}{{}} \\\\')
    add('C', lab, n, in_tex=keep, SIIIn=ci(s), z_SIIIn=ci(z), source='full_cohort_results.json')
# D. operating points
rows.append(r'\hline')
rows.append(r'\multicolumn{7}{@{}l}{\textit{D. Operating points, moderate+ vs NDA (full cohort, fixed rules, descriptive; apparent values, as NDA includes untested patients)}}\\')
rows.append(r' & & Sensitivity & NDA not flagged & PPV & NPV$^{e}$ & Flagged: NDA / Restr., \% \\')
for lab, key in [('$z_{S_{\\mathrm{IIIn}}}\\ge1.645$ (locked rule)', 'z_1645'), ('$>$ NDA 95th age/sex centile$^{d}$', 'centile_p95')]:
    o = OP[key]['moderate_plus_vs_normal']; f = OP[key]['pct_flagged']
    sens = f"{o['sens']['est']:.2f} [{o['sens']['lo']:.2f}, {o['sens']['hi']:.2f}]"
    spec = f"{o['spec']['est']:.3f}"; ppv = f"{o['ppv']['est']:.2f}"; npv = f"{o['npv']['est']:.3f}"
    fl = f"{f['Normal']['pct']:.1f} / {f['Restrictive']['pct']:.1f} [{f['Restrictive']['lo']:.1f}, {f['Restrictive']['hi']:.1f}]"
    rows.append(f"{lab} & {npn(o['n_pos'], o['n_neg'])} & {sens} & {spec} & {ppv} & {npv} & {fl} \\\\")
    add('D', key, npn(o['n_pos'], o['n_neg']), sens=ci(o['sens'], 'est', 3), nda_not_flagged=ci(o['spec'], 'est', 3), ppv=ci(o['ppv'], 'est', 3), npv=ci(o['npv'], 'est', 3),
        ppv_pool_prev=ci(o['ppv_pool'], 'est', 3), npv_pool_prev=ci(o['npv_pool'], 'est', 3),
        pct_flagged_nda=f"{f['Normal']['pct']} [{f['Normal']['lo']}, {f['Normal']['hi']}]",
        pct_flagged_mild=f"{f['Mild']['pct']} [{f['Mild']['lo']}, {f['Mild']['hi']}]",
        pct_flagged_restrictive=f"{f['Restrictive']['pct']} [{f['Restrictive']['lo']}, {f['Restrictive']['hi']}]", source='operating_point_results.json')
pd.DataFrame(csv2).to_csv(OUT + '/Table2_discrimination.csv', index=False)

IQ = J['normal_ventilator_IQR']; IQR_TXT = f"{IQ['RR'][0]:.0f}--{IQ['RR'][1]:.0f}" + r' min$^{-1}$ and TV ' + f"{IQ['TVkg'][0]:.1f}--{IQ['TVkg'][1]:.1f}"
CF_TXT = f"{OP['calibration_check_not_prespecified']['pct_normal_flagged_cross_fitted']:.1f}"
_o = OP['centile_p95']['moderate_plus_vs_normal']; NF_TXT = f"{_o['n_neg'] / (_o['n_pos'] + _o['n_neg']):.3f}"   # NPV when no one is flagged
T2 = r"""% Table 2 -- spans both columns (table*). Requires nothing beyond the IEEE template.
\begin{table*}[t]
\caption{Discrimination of moderate-or-worse obstruction by the intraoperative capnogram (AUROC [95\% CI])}
\label{tab:disc}
\centering
\footnotesize
\setlength{\tabcolsep}{3pt}
\renewcommand{\arraystretch}{1.08}
\begin{tabular}{@{}lcccccc@{}}
\hline
 & Pos/neg & Raw $S_{\mathrm{IIIn}}$ & $z_{S_{\mathrm{IIIn}}}$ & Demogr. & Combined & $\Delta$AUROC \\
\hline
""" + '\n'.join(rows) + r"""
\hline
\multicolumn{7}{@{}p{\textwidth}@{}}{\scriptsize Raw $S_{\mathrm{IIIn}}$ and $z_{S_{\mathrm{IIIn}}}$: scores, no model fitted to the outcome. Demogr.: out-of-fold logistic regression on age, sex, BMI, ASA, department;
Combined adds $z$ of $S_{\mathrm{IIIn}}$, upstroke and $\alpha$ and compliance/kg; $\Delta$ = Combined $-$ Demogr. CIs: 2,000 stratified resamples.
The full cohort reuses the 120 positives of A. $^{a}$Pre-specified, self-locked. $^{b}$Rate """ + IQR_TXT + r""" mL/kg PBW (NDA IQR).
$^{c}$Post hoc: rate, TV/kg, ETCO$_2$, expiratory time, I:E and PEEP. $^{d}$Cross-fitted lines flag """ + CF_TXT + r"""\% of NDA. $^{e}$No-flag NPV: """ + NF_TXT + r""".}\\
\end{tabular}
\end{table*}
"""
open(OUT + '/Table2_discrimination.tex', 'w').write(T2)
print(open(OUT + '/Table1_cohort.csv').read()[:600]); print(pd.DataFrame(csv2).iloc[:, :8].to_string())
