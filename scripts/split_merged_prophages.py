#!/usr/bin/env python3
"""Split geNomad prophage calls that contain two terL/portal/capsid sets.

Cut point: midpoint between the last structural gene of unit 1 and the first
structural gene of unit 2, then snapped to the largest intergenic gap within
+/- WINDOW bp. Boundaries are approximate (a few kb).

Outputs (out-dir): <id>a.fna, <id>b.fna, split_table.tsv
"""
import argparse, os, sys
import pandas as pd

STRUCT = 'terminase large|portal protein|major head'
WINDOW = 5000


def read_fasta(path):
    seq = []
    for line in open(path):
        if not line.startswith('>'):
            seq.append(line.strip())
    return ''.join(seq)


def wrap(s, n=80):
    return '\n'.join(s[i:i + n] for i in range(0, len(s), n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cds', default='results/prophages_wide/Fnu_wide_cds.tsv')
    ap.add_argument('--fna-dir', default='results/prophages_wide')
    ap.add_argument('--ids', nargs='+', default=[
        'GCA_037889135.1_pp1', 'GCA_037912005.1_pp1',
        'GCA_963552365.1_pp1', 'GCA_965278035.1_pp1'])
    ap.add_argument('--out-dir', default='results/prophages_wide_split')
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    c = pd.read_csv(a.cds, sep='\t')
    rows = []
    for pid in a.ids:
        d = c[c.id == pid].sort_values('start').reset_index(drop=True)
        seq = read_fasta(os.path.join(a.fna_dir, pid + '.fna'))
        terl = d[d['product'].str.contains('terminase large', case=False, na=False)]
        if len(terl) != 2:
            print(f'{pid}: {len(terl)} terL, skip', file=sys.stderr)
            continue
        mids = ((terl.start + terl.end) / 2).tolist()
        st = d[d['product'].str.contains(STRUCT, case=False, na=False)].copy()
        st['unit'] = [0 if abs((s + e) / 2 - mids[0]) <= abs((s + e) / 2 - mids[1]) else 1
                      for s, e in zip(st.start, st.end)]
        end1 = st[st.unit == 0].end.max()
        start2 = st[st.unit == 1].start.min()
        mid = (end1 + start2) // 2
        # candidate gaps between consecutive genes
        best, best_gap = mid, -1
        for i in range(len(d) - 1):
            g0, g1 = d.end[i], d.start[i + 1]
            gm = (g0 + g1) // 2
            if abs(gm - mid) <= WINDOW and end1 < gm < start2 and g1 - g0 > best_gap:
                best, best_gap = gm, g1 - g0
        cut = int(best)
        for tag, s in (('a', seq[:cut]), ('b', seq[cut:])):
            with open(os.path.join(a.out_dir, f'{pid}{tag}.fna'), 'w') as f:
                f.write(f'>{pid}{tag}\n{wrap(s)}\n')
        rows.append(dict(id=pid, length=len(seq), cut=cut, len_a=cut, len_b=len(seq) - cut,
                         end_unit1=int(end1), start_unit2=int(start2), gap_at_cut=int(best_gap)))
        print(f'{pid}: cut {cut} (a={cut}, b={len(seq) - cut}), gap {best_gap}')
    pd.DataFrame(rows).to_csv(os.path.join(a.out_dir, 'split_table.tsv'), sep='\t', index=False)


if __name__ == '__main__':
    main()
