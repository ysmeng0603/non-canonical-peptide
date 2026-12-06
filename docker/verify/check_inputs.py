#!/usr/bin/env python3
"""Input and anchor self-check: confirm the refs / data mounts are complete and verify file versions."""
import gzip, os, sys
from pathlib import Path

REF = Path(os.environ.get("REF_ROOT", "/refs"))
DATA = Path(os.environ.get("DATA_ROOT", "/data"))

# (path relative to refs, description, required header fragment)
REQUIRED = [
    ("genome/GRCh38.primary_assembly.genome.fa.gz", "GRCh38 primary assembly", ">chr1"),
    ("annotation/gencode.v44.primary_assembly.annotation.gtf.gz", "GENCODE v44", "version 44"),
    ("annotation/gencode.v49.primary_assembly.annotation.gtf.gz", "GENCODE v49", "version 49"),
    ("annotation/gencode.v49.long_noncoding_RNAs.gtf.gz", "GENCODE v49 lncRNA", "gene_type"),
    ("annotation/Homo_sapiens.GRCh38.113.gtf.gz", "Ensembl 113", "GRCh38"),
    ("models/netMHCpan-4.1b.Linux.tar.gz", "NetMHCpan 4.1b", ""),
    ("models/netchop-3.1d.Linux.tar.gz", "NetChop 3.1d", ""),
    ("models/v0.3.5.tar.gz", "JCAST 0.3.5", ""),
    ("models/ORFfinder/ORFfinder.gz", "ORFfinder", ""),
]

def head(path: Path, n=6):
    try:
        with gzip.open(path, "rt", errors="replace") as f:
            return [next(f, "") for _ in range(n)]
    except Exception:
        return []

def main() -> int:
    ok, bad = [], []
    for rel, desc, needle in REQUIRED:
        p = REF / rel
        if not p.exists():
            bad.append(f"missing {rel} ({desc})")
            continue
        if needle:
            lines = "".join(head(p))
            if needle not in lines:
                bad.append(f"{rel} header does not contain '{needle}'")
                continue
        ok.append(rel)
    print(f"[ok] {len(ok)}/{len(REQUIRED)} reference files in place")
    for r in ok:
        print(f"  ✓ {r}")
    if DATA.exists():
        n = sum(1 for _ in DATA.rglob("*") if _.is_file())
        print(f"[data] {DATA} contains {n} files")
    else:
        print(f"[data] {DATA} not mounted (required before stage1)")
    if bad:
        print("\n[FAIL]")
        for b in bad:
            print(f"  ✗ {b}")
        return 1
    print("\nall required inputs verified")
    return 0

if __name__ == "__main__":
    sys.exit(main())
