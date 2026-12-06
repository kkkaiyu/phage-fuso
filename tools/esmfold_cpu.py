#!/usr/bin/env python3
"""Monomer structure prediction with ESMFold (HuggingFace) for one FASTA record.

CPU by default (float32). Writes <out_dir>/<name>.pdb with pLDDT in the B-factor column.
Usage:
  python esmfold_cpu.py -i seq.faa -o /data1/Kai/tmp/rbp_round1 [--threads 16] [--device cpu|cuda]
"""
import argparse, os, re, time
import torch
from transformers import AutoTokenizer, EsmForProteinFolding

ap = argparse.ArgumentParser()
ap.add_argument("-i", "--input", required=True, help="FASTA with ONE sequence")
ap.add_argument("-o", "--outdir", required=True)
ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--device", default="cpu", choices=["cpu", "cuda"])
ap.add_argument("--chunk", type=int, default=64, help="trunk chunk size (smaller = less memory, slower)")
a = ap.parse_args()

# read single-record FASTA
name, seq = None, []
for line in open(a.input):
    line = line.strip()
    if line.startswith(">"):
        if name is not None:
            raise SystemExit("input FASTA has more than one record; split it first")
        name = re.sub(r"[^A-Za-z0-9_.-]+", "_", line[1:].split()[0])
    elif line:
        seq.append(line)
seq = "".join(seq).replace("*", "")
os.makedirs(a.outdir, exist_ok=True)
torch.set_num_threads(a.threads)
print(f"{name}: {len(seq)} aa, device={a.device}, threads={a.threads}", flush=True)

t0 = time.time()
tok = AutoTokenizer.from_pretrained("facebook/esmfold_v1")
model = EsmForProteinFolding.from_pretrained("facebook/esmfold_v1", low_cpu_mem_usage=True)
model = model.to(a.device).eval()
model.trunk.set_chunk_size(a.chunk)
print(f"model loaded in {time.time()-t0:.0f}s", flush=True)

t1 = time.time()
inp = tok([seq], return_tensors="pt", add_special_tokens=False)["input_ids"].to(a.device)
with torch.no_grad():
    out = model(inp)
pdb_text = model.output_to_pdb(out)[0]
print(f"prediction done in {time.time()-t1:.0f}s", flush=True)

stem = os.path.splitext(os.path.basename(a.input))[0]   # output named after the input file, not the FASTA header
pdb_path = os.path.join(a.outdir, f"{stem}.pdb")
open(pdb_path, "w").write(pdb_text)

# report B-factor scale (0-1 or 0-100) so we know whether rbpseg-sdp needs -np
bf = [float(l[60:66]) for l in pdb_text.splitlines() if l.startswith("ATOM")]
print(f"wrote {pdb_path}")
print(f"B-factor (pLDDT) min/mean/max = {min(bf):.3f} / {sum(bf)/len(bf):.3f} / {max(bf):.3f}")
