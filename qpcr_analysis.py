"""RT-qPCR expression analysis and visualisation.

Recreates thesis Figures 11 and 12 from Cq exports or Excel workbooks.
Compares pooled-control and run-matched normalisation and exports
quality-control audit tables and expression plots.
"""
from pathlib import Path
import re
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
CONDITIONS = ['Control', 'iC3b', 'H2O2', 'LPS', 'H2O2 + iC3b', 'LPS + iC3b']
GENES = ['IL6', 'IL1B', 'TNF', 'GAPDH', 'ACTB']
LABELS = ['Control', 'iC3b', 'H$_2$O$_2$', 'LPS', 'H$_2$O$_2$' + '\n+ iC3b', 'LPS\n+ iC3b']
POINTS = {'HMC3': ['#480CA8', '#7209B7', '#C242AF'], 'Retina': ['#3F37C9', '#4895EF', '#8BD8F0']}
EDGES = {'HMC3': ['#34087A', '#510682', '#8F2A80'], 'Retina': ['#2D278D', '#3268A7', '#6197A8']}
RUN2_PRIMER_SWAP_CONFIRMED = False

def cq(v):
    try:
        x = float(str(v).replace(',', '.'))
        return x if np.isfinite(x) and x > 0 else np.nan
    except (ValueError, TypeError):
        return np.nan

def gene(v):
    s = re.sub('[^A-Z0-9]', '', str(v).upper().replace('β', 'B').replace('α', 'A'))
    return {'IL6': 'IL6', 'IL1B': 'IL1B', 'TNF': 'TNF', 'TNFA': 'TNF', 'TNFALPHA': 'TNF', 'GAPDH': 'GAPDH', 'ACTB': 'ACTB'}.get(s)

def read_inputs(paths, model):
    rows = []
    for p in map(Path, paths):
        if p.suffix.lower() == '.xlsx':
            for sheet, df in pd.read_excel(p, sheet_name=None).items():
                m = re.fullmatch('run\\s*[_-]?(\\d+)', sheet, re.I)
                if not m:
                    continue
                cols = {re.sub('[^a-z0-9]', '', str(c).lower()): c for c in df.columns}
                for _, r in df.iterrows():
                    g = gene(r[cols['primer']])
                    c = re.sub('\\s+', '', str(r[cols['condition']])).lower()
                    condition = next((x for x in CONDITIONS if x.replace(' ', '').lower() == c), None)
                    if g and condition:
                        rows.append([model, int(m[1]), g, condition, cq(r[cols['ctwell1']]), cq(r[cols['ctwell2']]), p.name])
        else:
            m = re.search('R([123])\\b', p.name, re.I)
            if not m:
                raise ValueError(f'Run number missing: {p.name}')
            df = pd.read_csv(p, sep=';', dtype=str, encoding='utf-8-sig')
            wells = {}
            for w, v in zip(df['Well'], df['Cq']):
                if not isinstance(w, str):
                    continue
                a = re.fullmatch('([A-H])0?(\\d+)', w.strip(), re.I)
                if a:
                    key = a[1].upper() + str(int(a[2]))
                    if key in wells:
                        raise ValueError(f'Duplicate well {key} in {p.name}')
                    wells[key] = cq(v)
            for letter, g in zip('ABCDE', GENES):
                for i, c in enumerate(CONDITIONS):
                    w1, w2 = (letter + str(2 * i + 1), letter + str(2 * i + 2))
                    if w1 not in wells or w2 not in wells:
                        raise ValueError(f'Missing well {w1}/{w2}: {p.name}')
                    rows.append([model, int(m[1]), g, c, wells[w1], wells[w2], p.name])
    d = pd.DataFrame(rows, columns=['Model', 'Run', 'Gene', 'Condition', 'Cq1', 'Cq2', 'Source'])
    expected = {(r, g, c) for r in (1, 2, 3) for g in GENES for c in CONDITIONS}
    if len(d) != 90 or set(zip(d.Run, d.Gene, d.Condition)) != expected:
        raise ValueError(f'{model}: expected exactly 90 unique run/gene/condition rows. Check files.')
    return d

def analyse(d):
    d = d.copy()
    d['Original_Cq'] = d[['Cq1', 'Cq2']].mean(axis=1)
    d['Cleaned_Cq'] = d['Original_Cq']
    d['QC'] = 'PASS (provisional)'

    def reject(mask, reason):
        d.loc[mask, 'Cleaned_Cq'] = np.nan
        d.loc[mask, 'QC'] = d.loc[mask, 'QC'].map(lambda x: reason if x == 'PASS (provisional)' else x + '; ' + reason)
    reject(~(d.Cq1.between(0, 35, inclusive='right') & d.Cq2.between(0, 35, inclusive='right') & ((d.Cq1 - d.Cq2).abs() <= 1)), 'Missing/late/discordant technical duplicate')
    h = d.Model.eq('HMC3')
    reject(h & d.Run.eq(1), 'Run 1 invalid control references')
    reject(h & d.Run.eq(2) & d.Gene.eq('GAPDH') & d.Condition.eq('LPS + iC3b'), 'D12 multiple melt peaks')
    if not RUN2_PRIMER_SWAP_CONFIRMED:
        reject(h & d.Run.eq(2) & d.Gene.isin(['IL6', 'IL1B']), 'Unresolved primer identity')
    d['Cleaned_Gene'] = d.Gene
    if RUN2_PRIMER_SWAP_CONFIRMED:
        mask = h & d.Run.eq(2) & d.Gene.isin(['IL6', 'IL1B'])
        d.loc[mask, 'Cleaned_Gene'] = d.loc[mask, 'Gene'].map({'IL6': 'IL1B', 'IL1B': 'IL6'})
        reject(mask & d.Gene.eq('IL1B') & d.Condition.eq('LPS + iC3b'), 'B12 multiple melt peaks')
    reject(d.Model.eq('Retina') & d.Gene.isin(GENES[:3]), 'Retinal cytokine specificity not established')
    results = []
    for mode in ['Original', 'Cleaned']:
        gcol = 'Gene' if mode == 'Original' else 'Cleaned_Gene'
        a = d.rename(columns={gcol: 'Target'}).copy()
        keys = ['Model', 'Run', 'Condition']
        refs = a[a.Target.isin(GENES[3:])].pivot(index=keys, columns='Target', values=mode + '_Cq').reindex(columns=GENES[3:])
        ref = refs.mean(axis=1, skipna=mode == 'Original').rename('Reference_Cq')
        a = a[a.Target.isin(GENES[:3])].merge(ref.reset_index(), on=keys, how='left')
        a['Delta_Cq'] = a[mode + '_Cq'] - a.Reference_Cq
        group = ['Model', 'Target'] + (['Run'] if mode == 'Cleaned' else [])
        ctrl = a[a.Condition.eq('Control')].groupby(group).Delta_Cq.mean().rename('Control_Delta_Cq')
        a = a.merge(ctrl.reset_index(), on=group, how='left')
        a['log2FC'] = a.Control_Delta_Cq - a.Delta_Cq
        a['Analysis'] = mode
        results.append(a[['Model', 'Run', 'Target', 'Condition', 'Analysis', 'Delta_Cq', 'Reference_Cq', 'Control_Delta_Cq', 'log2FC', 'QC']])
    return (d, pd.concat(results, ignore_index=True))

def plots(a, out):
    plt.rcParams.update({'font.family': ['Arial', 'DejaVu Sans'], 'font.size': 8, 'axes.linewidth': 0.8, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})

    def panel(ax, model, g, mode, limits):
        sub = a[(a.Model == model) & (a.Target == g) & (a.Analysis == mode)]
        for r in (1, 2, 3):
            y = sub[sub.Run == r].set_index('Condition').log2FC.reindex(CONDITIONS).to_numpy()
            ax.plot(range(6), y, color=EDGES[model][r - 1], lw=0.6, alpha=0.35, zorder=1)
            ax.scatter(range(6), y, s=25, facecolor=POINTS[model][r - 1], edgecolor=EDGES[model][r - 1], linewidth=0.8, zorder=3)
        ax.axhline(0, color='.45', ls='--', lw=0.8)
        ax.set_ylim(*limits)
        ax.set_xticks(range(6), LABELS, fontsize=7)
        ax.set_xlim(-0.35, 5.35)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_ylabel('$\\log_2$ fold change')

    def legend(fig, model):
        handles = [Line2D([], [], marker='o', ls='', markerfacecolor=p, markeredgecolor=e, label=f'Run {i + 1}', markersize=5) for i, (p, e) in enumerate(zip(POINTS[model], EDGES[model]))]
        fig.legend(handles=handles, loc='upper center', ncol=3, frameon=False, title='Biological Run', bbox_to_anchor=(0.5, 0.995))

    def limits(model):
        y = a.loc[a.Model.eq(model), 'log2FC'].dropna()
        lo = min(0, y.min())
        hi = max(0, y.max())
        pad = max(0.5, 0.15 * (hi - lo))
        return (lo - pad, hi + pad)

    def save(fig, name):
        for ext in ['png', 'pdf', 'svg']:
            fig.savefig(out / f'{name}.{ext}', dpi=600, bbox_inches='tight')
        plt.close(fig)
    fig, axes = plt.subplots(3, 2, figsize=(8.3, 9.5))
    legend(fig, 'HMC3')
    for i, g in enumerate(GENES[:3]):
        for j, mode in enumerate(['Original', 'Cleaned']):
            panel(axes[i, j], 'HMC3', g, mode, limits('HMC3'))
            if i == 0:
                axes[i, j].set_title(mode, fontweight='bold')
        axes[i, 0].annotate(g, (-0.27, 0.5), xycoords='axes fraction', rotation=90, ha='center', va='center', fontweight='bold')
    fig.subplots_adjust(left=0.15, right=0.98, bottom=0.07, top=0.89, hspace=0.48, wspace=0.32)
    fig.text(0.5, 0.015, 'Original: pooled control, unfiltered. Cleaned: run-matched control, provisional QC.', ha='center', fontsize=8)
    save(fig, 'Figure_11_HMC3')
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.8))
    legend(fig, 'Retina')
    for ax, g in zip(axes, GENES[:3]):
        panel(ax, 'Retina', g, 'Original', limits('Retina'))
        ax.set_title(g, fontweight='bold')
    fig.subplots_adjust(left=0.07, right=0.99, bottom=0.23, top=0.73, wspace=0.4)
    fig.text(0.5, 0.025, 'Unfiltered apparent fold changes — cytokine amplification not validated; not quantitative expression.', ha='center', fontsize=8)
    save(fig, 'Figure_12_Retina')

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--hmc3', nargs='+')
    p.add_argument('--retina', nargs='+')
    p.add_argument('--out')
    args = p.parse_args()
    if args.hmc3 and args.retina and args.out:
        h, r, out = (args.hmc3, args.retina, Path(args.out))
    else:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk()
        root.withdraw()
        root.attributes('-topmost', True)
        try:
            types = [('Cq CSV or Excel', '*.csv *.xlsx'), ('All files', '*.*')]
            h = filedialog.askopenfilenames(title='HMC3: select 3 Quantification Cq CSVs OR one original Excel workbook', filetypes=types)
            if not h:
                return
            r = filedialog.askopenfilenames(title='Retina: select 3 Quantification Cq CSVs OR one original Excel workbook', filetypes=types)
            if not r:
                return
            folder = filedialog.askdirectory(title='Choose output folder')
            if not folder:
                return
            out = Path(folder)
        finally:
            root.destroy()
    out.mkdir(parents=True, exist_ok=True)
    d, a = analyse(pd.concat([read_inputs(h, 'HMC3'), read_inputs(r, 'Retina')], ignore_index=True))
    d.to_csv(out / 'QC_audit.csv', index=False)
    a.to_csv(out / 'Figure_data.csv', index=False)
    plots(a, out)
    print('Saved figures and audit tables to', out)
if __name__ == '__main__':
    main()
