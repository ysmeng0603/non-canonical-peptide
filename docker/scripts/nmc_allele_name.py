#!/usr/bin/env python3
"""Convert the allele notation in the candidate table to the notation NetMHCpan accepts.

    HLA-A*03:01  ->  HLA-A0301
    A*03:01:01   ->  HLA-A0301

MHC_pseudo.dat of NetMHCpan-4.1b only accepts `HLA-<gene><field2><field3>` (no * and no :);
passing `HLA-A*03:01` directly fails with
    Error. HLA-A*03:01 cannot be found in hla_pseudo list
The third field (e.g. the trailing 01 of 03:01:01) is ignored — this is also what
stage3_tasks.to_nmc does.

Usage: nmc_allele_name.py <in.txt> <out.txt>
"""
import re
import sys

PAT = re.compile(r"^(?:HLA-)?([ABC])\*(\d+):(\d+)")


def to_nmc(a):
    m = PAT.match(a.strip())
    if not m:
        return None
    return "HLA-%s%s%s" % (m.group(1), m.group(2), m.group(3))


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    out = set()
    with open(src) as fh:
        for line in fh:
            a = line.strip()
            if not a:
                continue
            n = to_nmc(a)
            if n:
                out.add(n)
    with open(dst, "w") as fh:
        for n in sorted(out):
            fh.write(n + "\n")


if __name__ == "__main__":
    main()