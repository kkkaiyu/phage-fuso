#!/usr/bin/env python3
"""Build the prophage set with merged calls replaced by their split halves.

Inputs : results/prophages_wide/Fnu_wide_prophages.tsv  (+ <id>.fna)
         results/prophages_wide_split/split_table.tsv   (+ <id>a.fna / <id>b.fna)
         out/prophage_annot_wide/{pharokka,phold}/<id>
         out/prophage_annot_wide_split/{pharokka,phold}/<id>a|b
Outputs: results/prophages_wide2/<id>.fna (symlinks), Fnu_wide2_prophages.tsv/.fna
         out/prophage_annot_wide2/{pharokka,phold}/<id> (symlinks)

Split halves inherit virus_score, n_hallmarks, marker_enrichment, taxonomy and
touches_contig_end from the parent (see column split_from). Coordinates assume
the prophage FASTA is in genome-forward orientation, 1-based inclusive.
"""
import argparse, os, sys
import pandas as pd


def read_fasta(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>'))


def wrap(s, n=80):
    return '\n'.join(s[i:i + n] for i in range(0, len(s), n))


def link(src, dst):
    src = os.path.abspath(src)
    if os.path.lexists(dst):
        os.remove(dst)
    os.symlink(src, dst)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--prophages', default='results/prophages_wide/Fnu_wide_prophages.tsv')
    ap.add_argument('--fna-dir', default='results/prophages_wide')
    ap.add_argument('--split-dir', default='results/prophages_wide_split')
    ap.add_argument('--annot-dir', default='out/prophage_annot_wide')
    ap.add_argument('--split-annot-dir', default='out/prophage_annot_wide_split')
    ap.add_argument('--out-fna-dir', default='results/prophages_wide2')
    ap.add_argument('--out-annot-dir', default='out/prophage_annot_wide2')
    ap.add_argument('--label', default='Fnu_wide2')
    a = ap.parse_args()

    p = pd.read_csv(a.prophages, sep='\t')
    sp = pd.read_csv(os.path.join(a.split_dir, 'split_table.tsv'), sep='\t')
    cut = dict(zip(sp.id, sp.cut))
    os.makedirs(a.out_fna_dir, exist_ok=True)
    for sub in ('pharokka', 'phold'):
        os.makedirs(os.path.join(a.out_annot_dir, sub), exist_ok=True)

    rows = []
    for _, r in p.iterrows():
        if r['id'] not in cut:
            r = r.copy(); r['split_from'] = ''
            rows.append((r, a.fna_dir, a.annot_dir, r['id']))
            continue
        c = int(cut[r['id']])
        for tag, s, e in (('a', r['start'], r['start'] + c - 1), ('b', r['start'] + c, r['end'])):
            q = r.copy()
            q['id'] = r['id'] + tag
            q['start'], q['end'], q['length'] = s, e, e - s + 1
            q['split_from'] = r['id']
            rows.append((q, a.split_dir, a.split_annot_dir, q['id']))

    out, fa = [], []
    for q, fdir, adir, pid in rows:
        src = os.path.join(fdir, pid + '.fna')
        if not os.path.exists(src):
            sys.exit(f'missing fasta {src}')
        seq = read_fasta(src)
        if len(seq) != int(q['length']):
            print(f'WARN {pid}: fasta {len(seq)} != table {q["length"]}', file=sys.stderr)
        q['gc'] = round((seq.upper().count('G') + seq.upper().count('C')) / max(len(seq), 1), 4)
        link(src, os.path.join(a.out_fna_dir, pid + '.fna'))
        for sub in ('pharokka', 'phold'):
            for suf in ('', '.log', '.done'):
                s_ = os.path.join(adir, sub, pid + suf)
                if os.path.lexists(s_):
                    link(s_, os.path.join(a.out_annot_dir, sub, pid + suf))
        fa.append(f'>{pid}\n{wrap(seq)}\n')
        out.append(q)

    t = pd.DataFrame(out)
    t.to_csv(os.path.join(a.out_fna_dir, f'{a.label}_prophages.tsv'), sep='\t', index=False)
    with open(os.path.join(a.out_fna_dir, f'{a.label}_prophages.fna'), 'w') as f:
        f.write(''.join(fa))
    print(f'{len(p)} -> {len(t)} prophages; split {len(cut)}; wrote {a.out_fna_dir}')


if __name__ == '__main__':
    main()
