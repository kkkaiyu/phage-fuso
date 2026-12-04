#!/usr/bin/env python3
"""Overview of prophage groups: one stacked bar per non-singleton group, coloured by host taxon.

Groups are single-linkage connected components (see `fuso cluster`), so each
row also prints the minimum pairwise ANI inside the group when a summary table is given.
Known phages are not counted in the bars; they are marked with a diamond and named.

Outputs: cluster_overview_<tag>_{light,dark}.png and cluster_overview_<tag>.tsv
"""
import argparse, os
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

HUES = ['animalis', 'polymorphum', 'nucleatum', 'other']
LABEL = {'animalis': 'F. animalis', 'polymorphum': 'F. polymorphum',
         'nucleatum': 'F. nucleatum (incl. subsp.)', 'other': 'Other'}
THEME = {
    'light': dict(bg='#ffffff', fg='#191919', mute='#6b7078', grid='#e6e8eb',
                  animalis='#257de0', polymorphum='#f47230', nucleatum='#00b894', other='#aeb3ba'),
    'dark': dict(bg='#191919', fg='#f2f2f2', mute='#9aa0a8', grid='#2c2f33',
                 animalis='#338ced', polymorphum='#e76624', nucleatum='#00a888', other='#5d626a'),
}


def hue_of(taxon):
    t = str(taxon)
    if t == 'known phage':
        return 'known'
    if t == 'Fusobacterium animalis':
        return 'animalis'
    if t == 'Fusobacterium polymorphum':
        return 'polymorphum'
    if t.startswith('Fusobacterium nucleatum'):
        return 'nucleatum'
    return 'other'


def draw(rows, single, mode, path, title):
    th = THEME[mode]
    n = len(rows)
    fig_h = max(4.0, 0.21 * n + 2.2)
    fig, ax = plt.subplots(figsize=(12, fig_h), facecolor=th['bg'])
    ax.set_facecolor(th['bg'])
    xmax = max(r['n_prophage'] for r in rows) * 1.0
    for i, r in enumerate(rows):
        left = 0
        for h in HUES:
            v = r[h]
            if v:
                ax.barh(i, v, left=left, height=0.72, color=th[h], edgecolor=th['bg'], linewidth=1.2)
                left += v
        right = f"n={r['n_prophage']} · {r['kb_min']:.0f}–{r['kb_max']:.0f} kb"
        if pd.notna(r.get('min_ani')):
            right += f" · min ANI {r['min_ani']:.1f}"
        if r['known']:
            names = r['known_names'].split(', ')
            right += '  \u25c6 ' + names[0] + (f' +{len(names) - 1}' if len(names) > 1 else '')
        ax.text(xmax * 1.03, i, right, va='center', ha='left', fontsize=7.5, color=th['mute'])
    ax.set_yticks(range(n))
    ax.set_yticklabels([r['cluster'] for r in rows], fontsize=7.5, color=th['fg'])
    ax.invert_yaxis()
    ax.set_xlim(0, xmax * 1.0)
    ax.set_ylim(n - 0.4, -0.9)
    ax.tick_params(axis='x', colors=th['mute'], labelsize=8)
    ax.tick_params(axis='y', length=0)
    ax.xaxis.grid(True, color=th['grid'], lw=0.8)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel('prophages per group', color=th['mute'], fontsize=9)
    handles = [Patch(facecolor=th[h], label=LABEL[h]) for h in HUES]
    handles.append(Line2D([], [], ls='', label='\u25c6 group contains a known phage'))
    leg = ax.legend(handles=handles, loc='lower right', frameon=False, fontsize=8)
    for t in leg.get_texts():
        t.set_color(th['fg'])
    fig.suptitle(title, x=0.01, ha='left', fontsize=11, color=th['fg'], y=0.995)
    fig.text(0.01, 0.01 if n > 20 else 0.02, single, ha='left', fontsize=8, color=th['mute'])
    fig.subplots_adjust(left=0.07, right=0.68, top=1 - 0.9 / fig_h, bottom=0.9 / fig_h)
    fig.savefig(path, dpi=170, facecolor=th['bg'])
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--scope', help='fills the paths from results/scopes/<scope>/ and the tag')
    ap.add_argument('--clusters', help='clusters.tsv')
    ap.add_argument('--summary', default=None, help='cluster_summary.tsv (for min ANI)')
    ap.add_argument('--tag', default=None)
    ap.add_argument('--min-size', type=int, default=2, help='smallest group size to draw (prophages, known phages excluded)')
    ap.add_argument('--out-dir')
    a = ap.parse_args(argv)
    if a.scope:
        base = f'results/scopes/{a.scope}'
        a.clusters = a.clusters or f'{base}/clusters.tsv'
        a.summary = a.summary or f'{base}/cluster_summary.tsv'
        a.out_dir = a.out_dir or f'{base}/figures'
        a.tag = a.tag or a.scope
    if not (a.clusters and a.out_dir):
        ap.error('give --scope, or --clusters and --out-dir')
    a.tag = a.tag or 'clusters'
    os.makedirs(a.out_dir, exist_ok=True)

    c = pd.read_csv(a.clusters, sep='\t')
    c['hue'] = c.taxon.map(hue_of)
    ani = {}
    if a.summary and os.path.exists(a.summary):
        s = pd.read_csv(a.summary, sep='\t')
        if 'min_pairwise_ani' in s.columns:
            ani = dict(zip(s.cluster, s.min_pairwise_ani))

    rows = []
    for cl, g in c.groupby('cluster'):
        pro = g[g.hue != 'known']
        known = g[g.hue == 'known']
        r = dict(cluster=cl, n_prophage=len(pro), known=len(known) > 0,
                 known_names=', '.join(known.id.astype(str)),
                 kb_min=g.length.min() / 1000, kb_max=g.length.max() / 1000,
                 min_ani=ani.get(cl, float('nan')))
        for h in HUES:
            r[h] = int((pro.hue == h).sum())
        rows.append(r)
    df = pd.DataFrame(rows)
    single = df[(df.n_prophage + df.known.astype(int)) == 1]
    sp = single[single.n_prophage == 1]
    big = df[df.n_prophage >= a.min_size].copy()
    # known-phage-only or singleton groups that hold a known phage are listed in the text, not drawn
    big = big.sort_values(['n_prophage', 'cluster'], ascending=[False, True])
    big.to_csv(os.path.join(a.out_dir, f'cluster_overview_{a.tag}.tsv'), sep='\t', index=False)

    comp = {h: int(sp[h].sum()) for h in HUES}
    single_txt = (f"{len(sp)} single-prophage groups not drawn: "
                  + ', '.join(f"{LABEL[h]} {comp[h]}" for h in HUES if comp[h]) + '.')
    title = (f"{len(big)} prophage groups with ≥{a.min_size} members "
             f"(ANI ≥95%, AF ≥85%, single linkage; {int(df.n_prophage.sum())} prophages)")
    for mode in ('light', 'dark'):
        draw(big.to_dict('records'), single_txt, mode,
             os.path.join(a.out_dir, f'cluster_overview_{a.tag}_{mode}.png'), title)
    print(f'drew {len(big)} groups; {single_txt}')

