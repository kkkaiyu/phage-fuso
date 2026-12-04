"""Small shared helpers (FASTA reading/writing)."""
import re

BAD_NAME = re.compile(r"[^A-Za-z0-9._-]")


def read_fasta(path):
    """Return {name: sequence}; name is the first word of the header."""
    seqs, name, buf = {}, None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def wrap(seq, width=80):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))
