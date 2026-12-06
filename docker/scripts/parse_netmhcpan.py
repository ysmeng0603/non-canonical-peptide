#!/usr/bin/env python3
"""Parse the NetMHCpan text output -> one TSV per prediction unit.

Called by stage3_hla.sh: parse_netmhcpan.py <binding root directory>
"""
import glob, os, sys, csv
root = sys.argv[1]
rows_all = 0
# Column layout (measured 16~17 columns for this version; the trailing BindLevel appears
# only when a threshold is hit), located by header name
COLS = ["Pos", "MHC", "Peptide", "Core", "Of", "Gp", "Gl", "Ip", "Il", "Icore",
        "Identity", "Score_EL", "%Rank_EL", "Score_BA", "%Rank_BA", "Aff(nM)", "BindLevel"]

def write_unit(unit_dir):
    """Parse all *.txt under one prediction unit directory, write <unit>_binding.tsv, return the row count."""
    unit = os.path.basename(unit_dir)
    recs = []
    for f in sorted(glob.glob(os.path.join(unit_dir, "*.txt"))):
        if os.path.basename(f).startswith("nmcp_err"):
            continue
        allele_file = os.path.basename(f)[:-4]
        for line in open(f, errors="replace"):
            parts = line.split()
            if len(parts) < 16 or not parts[0].isdigit():
                continue
            d = dict(zip(COLS, parts[:16]))
            try:
                el = float(d["%Rank_EL"]); ba = float(d["%Rank_BA"]); aff = float(d["Aff(nM)"])
            except ValueError:
                continue
            recs.append({
                "unit": unit,
                "allele_file": allele_file,
                "allele": d["MHC"],
                "peptide": d["Peptide"],
                "len": len(d["Peptide"]),
                "source_id": d["Identity"],
                "score_EL": float(d["Score_EL"]),
                "rank_EL": el,
                "score_BA": float(d["Score_BA"]),
                "rank_BA": ba,
                "aff_nM": aff,
                "bind_level": "Strong" if el < 0.5 else ("Weak" if el < 2.0 else "None"),
            })
    if not recs:
        return 0
    tsv = os.path.join(unit_dir, "%s_binding.tsv" % unit)
    with open(tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(recs[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(recs)
    n_s = sum(1 for r in recs if r["bind_level"] == "Strong")
    n_w = sum(1 for r in recs if r["bind_level"] == "Weak")
    n_pep = len({r["peptide"] for r in recs})
    n_bind_pep = len({r["peptide"] for r in recs if r["bind_level"] != "None"})
    print("  %-42s %6d rows / %5d peptides, strong %5d, weak %5d, binding peptides %5d"
          % (unit[:42], len(recs), n_pep, n_s, n_w, n_bind_pep))
    return len(recs)

for unit_dir in sorted(glob.glob(os.path.join(root, "*"))):
    if not os.path.isdir(unit_dir):
        continue
    rows_all += write_unit(unit_dir)

if rows_all == 0:
    sys.exit("[ERR] no NetMHCpan results could be parsed")
print("Total %d rows" % rows_all)

# Record the alleles that failed (usually novel alleles absent from the NetMHCpan reference
# library — a data-coverage limitation)
for unit_dir in sorted(glob.glob(os.path.join(root, "*"))):
    if not os.path.isdir(unit_dir):
        continue
    errs = sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(unit_dir, "*.err")))
    if errs:
        open(os.path.join(unit_dir, "skipped_alleles.txt"), "w").write("\n".join(errs) + "\n")
        print("  [note] %s: %d alleles had no results: %s"
              % (os.path.basename(unit_dir), len(errs), ", ".join(errs)))