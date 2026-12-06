#!/usr/bin/env python3
"""Coding filter: intersect CPAT ∩ CPC2 and use that to select coding ORFs from ORFfinder.

Conventions of the upstream 02_ORF_prediction/{lncRNA,pseudogenes}:
  - CPAT: called coding when Coding_prob >= cutoff (0.364)
  - CPC2: called coding when the last-column label is "coding"
  - only transcripts called coding by **both** tools proceed downstream

Inputs (produced by stage2b):
  <dir>/cpat/cpat_out.ORF_prob.best.tsv   has a header, contains seq_ID and Coding_prob
  <dir>/cpc2/cpc2_out                     no header, the label is in the **last column**
                                          (the header line "#ID" has one column fewer than
                                          the data rows, so it cannot be picked by column index)
  <dir>/orf/orf_protein.fasta             ORFfinder protein output (optional)

Outputs:
  <dir>/coding/coding_ids.txt             coding transcript IDs
  <dir>/coding/coding_orf_protein.fasta   ORF protein sequences of those transcripts (if an ORF exists)

Usage: coding_filter.py <branch_dir> [cpat_cutoff]
"""
import os
import re
import sys


def read_cpat(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        try:
            si, ci = hdr.index("seq_ID"), hdr.index("Coding_prob")
        except ValueError:
            return out
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) <= max(si, ci):
                continue
            try:
                # Inside, CPAT runs sequence names through R's toupper(), so IDs get
                # uppercased, whereas CPC2 keeps them as-is. Key everything by the
                # uppercased ID here, and switch back to the original ID on output.
                out[c[si].upper()] = (float(c[ci]), c[si])
            except ValueError:
                pass
    return out


def read_cpc2(path):
    """CPC2 output has no header; the label is in the last column ('coding' / 'noncoding')."""
    out = {}
    if not os.path.exists(path):
        return out
    with open(path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            out[c[0].upper()] = c[-1].strip()
    return out


def orf_base_id(header_token):
    """Recover the transcript ID from an ORFfinder ORF header.

    ORFfinder's header format varies with version/options; three were observed:
        >lcl|ENST00000642151.1_1 [76 - 1041] ...      (-outfmt 0 without -find)
        >lcl|ENST00000642151.1_2 (reverse) ...
        >lcl|ORF1_ENST00000653257.1:162:425 unnamed   (format observed in this image)
    Strip, in order, the "lcl|" prefix, the coordinate suffix ([..] / (..) / :start:end),
    and the index at the start or end ("ORF<n>_" or "_<n>").
    """
    t = header_token.strip()
    if t.startswith("lcl|"):
        t = t[4:]
    t = t.split("[")[0].split("(")[0]
    t = re.sub(r":\d+:\d+$", "", t)          # :162:425
    t = re.sub(r"^ORF\d+_", "", t)            # ORF1_
    t = re.sub(r"_\d+$", "", t)               # _1
    return t


def main():
    d = sys.argv[1]
    cutoff = float(sys.argv[2]) if len(sys.argv) > 2 else 0.364

    cp = read_cpat(os.path.join(d, "cpat", "cpat_out.ORF_prob.best.tsv"))
    cc = read_cpc2(os.path.join(d, "cpc2", "cpc2_out"))

    # Fail loudly when neither tool produced output; do not emit empty files that look like success
    if not cp and not cc:
        sys.exit("[ERR] Both CPAT and CPC2 results are empty, cannot do coding filtering")

    def _v(x):
        return x[0] if isinstance(x, tuple) else x

    def _id(x):
        return x[1] if isinstance(x, tuple) else x

    coding = sorted(_id(v) for k, v in cp.items()
                    if _v(v) >= cutoff and cc.get(k) == "coding")
    cpat_only = sum(1 for v in cp.values() if _v(v) >= cutoff)
    cpc2_only = sum(1 for v in cc.values() if v == "coding")
    print(f"CPAT results: {len(cp)} (>= {cutoff}: {cpat_only}), "
          f"CPC2 results: {len(cc)} (coding: {cpc2_only}), "
          f"coded by intersection: {len(coding)}")
    if cp and not cc:
        print("[warn] CPC2 results are empty, falling back to CPAT only")
        coding = sorted(_id(v) for v in cp.values() if _v(v) >= cutoff)
    elif cc and not cp:
        print("[warn] CPAT results are empty, falling back to CPC2 only")
        coding = sorted(t for t, v in cc.items() if v == "coding")

    os.makedirs(os.path.join(d, "coding"), exist_ok=True)
    ids_path = os.path.join(d, "coding", "coding_ids.txt")
    with open(ids_path, "w") as fh:
        fh.write("\n".join(coding) + ("\n" if coding else ""))

    # Filter ORF protein sequences
    # The circRNA branch no longer makes ORFfinder run with -outfmt 0; proteins are
    # translated directly from nucleotides by filter_bsj_orf.py, so this file being
    # absent is normal and not a problem.
    src = os.path.join(d, "orf", "orf_protein.fasta")
    if not os.path.exists(src):
        print("[info] No ORFfinder protein output (the circRNA branch translates nucleotides directly; this is normal)")
        return
    ids = set(coding)
    ids_up = {i.upper() for i in ids}
    dst = os.path.join(d, "coding", "coding_orf_protein.fasta")
    n = 0
    keep = False
    with open(src) as fh, open(dst, "w") as out:
        for line in fh:
            if line.startswith(">"):
                tok = line[1:].split()[0]
                base = orf_base_id(tok)
                # The header may also carry the ID directly, as in ">ENST000001234.1"
                bu = base.upper()
                keep = (base in ids or tok in ids
                        or bu in ids_up or tok.upper() in ids_up
                        or bu.split(".")[0] in {i.split(".")[0] for i in ids_up})
                if keep:
                    n += 1
            if keep:
                out.write(line)
    print(f"Coding ORF protein sequences: {n} -> {dst}")


if __name__ == "__main__":
    main()