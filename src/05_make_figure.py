#!/usr/bin/env python3
"""Step 5 - Figure 1: resolution by secondary-structure class (violin + box), PNG (600 dpi by default).

Panel A: all entries. Panel B: one random entry per 30% sequence-identity cluster (seed 0,
the same representatives as 'dedup30' in step 3). Values above 4.5 A are drawn at 4.5 A;
the y axis is inverted so better resolution is higher. Whiskers = 5th-95th percentiles.

Usage: python src/05_make_figure.py --table data/entries_table.csv --out outputs/Fig1_resolution_by_ss_class.png
"""
import argparse, os, sys
import pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from common import CLASSES, dedup
import sys as _sys
if hasattr(_sys.stdout, 'reconfigure'):
    _sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # Windows consoles

COLORS = {'helix-rich': '#d1495b', 'mixed': '#8d8d8d', 'β-rich': '#00798c'}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--table', default='data/entries_table.csv')
    ap.add_argument('--out', default='outputs/Fig1_resolution_by_ss_class.png')
    ap.add_argument('--dpi', type=int, default=600, help='v1.0 used 300 dpi; 600 dpi suits journal graphics requirements')
    a = ap.parse_args()
    df = pd.read_csv(a.table)
    d30 = dedup(df, 'c30', 0)
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.6), sharey=True)
    for ax, (d, title) in zip(axs, [(df, 'A  All X-ray entries'),
                                    (d30, 'B  One entry per 30% sequence-identity cluster')]):
        data = [d.loc[d.cls == c, 'res'].clip(upper=4.5).values for c in CLASSES]
        vp = ax.violinplot(data, showextrema=False, widths=0.85)
        for body, c in zip(vp['bodies'], CLASSES):
            body.set_facecolor(COLORS[c]); body.set_alpha(0.45); body.set_edgecolor('none')
        ax.boxplot(data, widths=0.18, showfliers=False, medianprops=dict(color='k', lw=1.6), whis=(5, 95))
        for i, c in enumerate(CLASSES):
            x = d.loc[d.cls == c, 'res']
            ax.text(i + 1, 4.85, f'n={len(x):,}\nmed {x.median():.2f} Å', ha='center', va='bottom', fontsize=8)
        ax.set_xticks([1, 2, 3], CLASSES); ax.set_title(title, fontsize=10, loc='left'); ax.grid(axis='y', alpha=.3)
    axs[0].set_ylabel('Reported resolution (Å); values >4.5 Å shown at 4.5')
    axs[0].set_ylim(0.55, 4.9); axs[0].invert_yaxis()
    fig.text(0.5, 0.005, 'Boxes: IQR and median; whiskers: 5th–95th percentile. Helix-rich: ≥50% helix residues; '
             'β-rich: ≥50% strand residues (RCSB PROMOTIF annotations).', ha='center', fontsize=7.5)
    plt.tight_layout(rect=(0, 0.03, 1, 1))
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    plt.savefig(a.out, dpi=a.dpi)
    print('figure ->', a.out)


if __name__ == '__main__':
    main()
