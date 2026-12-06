#!/usr/bin/env python3
"""NetMHCpan task orchestration for stage3.

Why this kind of script is needed
---------------------------------
The upstream (`03_HLA_I_binding_prediction/*`) predictions work at **per-sample** granularity:
  genotype of sample S -> that sample's own differential-peptide FASTA -> `netMHCpan -a <each allele of S> -f <S's FASTA>`
That is exactly how `pseudogenes_netMHCpan.R` in the lncRNA/pseudogene branch of the paper does it:
  generate `step8_netMHCpan/.../SRR_Files_only_up/<SRR>.fasta` per SRR,
  then join with `HLA_1.txt` (file_name <-> HLA) into a task table and run it.

This project has only 5 samples, 3 of which were typed successfully, and the JCAST results of the AS
branch are aggregated **per comparison group** (HC_vs_RA), not split per sample. So we use
"genotype equivalence classes" here:
  samples with the same genotype have the same set of HLA alleles, and predicting for those alleles
  yields exactly the same results, so there is no need to run them repeatedly. We therefore group
  the samples by "allele set" and run once per group.
  The union of samples within a group = the equivalent of the paper's per-sample results under
  "same genotype".

Two modes
---------
  group   run by genotype equivalence class, the input is the peptide FASTA for that group (default / currently available)
  sample  strict per-sample: every sample must have its own peptide FASTA (specified with
          --fasta-template using a template like `{sample}`). A missing FASTA for some sample raises
          an error instead of silently falling back to group.

Outputs
-------
  <out>/hla/genotype_groups.tsv        genotype grouping table
  <out>/binding/<TAG>/<allele>.txt     raw NetMHCpan stdout
  <out>/binding/<TAG>/task.tsv         the task table actually run (traceable)

Usage:
  stage3_tasks.py groups  --hla-dir <dir> --out <hla/genotype_groups.tsv>
  stage3_tasks.py tasks   --mode group --stage2-dir <...> --psq "psq_T1.fasta psq_T2.fasta" \
                          --groups <tsv> --out-dir <...> --task-out <task.tsv>
"""
import argparse
import glob
import itertools
import json
import os
import re
import sys


# --- allele naming ----------------------------------------------------------
def to_nmc(a):
    """arcasHLA's A*03:01:01 -> NetMHCpan's HLA-A0301.

    NetMHCpan was measured to require the `HLA-` prefix, no colons, and only the first two
    segments (keeping the third makes it report "cannot be found in hla_pseudo list").
    Only two parts are used: field 1 and field 2.
    """
    m = re.match(r"^([ABC])\*(\d+):(\d+)", a.strip())
    if not m:
        return None
    return "HLA-%s%s%s" % (m.group(1), m.group(2), m.group(3))


def load_genotypes(hla_dir):
    """Return {sample: [NetMHCpan alleles, ...]}, skipping empty genotypes."""
    out = {}
    for f in sorted(glob.glob(os.path.join(hla_dir, "*.genotype.json"))):
        srr = os.path.basename(f)[: -len(".genotype.json")]
        try:
            data = json.load(open(f))
        except Exception as e:
            print("[warn] failed to parse %s: %s" % (f, e), file=sys.stderr)
            continue
        al = []
        for hits in data.values():
            for h in hits:
                n = to_nmc(h)
                if n and n not in al:
                    al.append(n)
        if al:
            out[srr] = sorted(al)
    return out


# --- subcommand: genotype grouping ------------------------------------------
def cmd_groups(args):
    geno = load_genotypes(args.hla_dir)
    if not geno:
        sys.exit("[ERR] no valid genotypes (%s/*.genotype.json)" % args.hla_dir)

    by_key = {}
    for srr, al in geno.items():
        by_key.setdefault(tuple(al), []).append(srr)

    rows = []
    for i, (al, srrs) in enumerate(sorted(by_key.items(), key=lambda kv: -len(kv[1])), 1):
        tag = "G%d" % i
        for srr in sorted(srrs):
            rows.append((tag, srr, ",".join(sorted(srrs)), ",".join(al), len(al)))

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("group\tsample\tgroup_samples\talleles\tn_alleles\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print("genotype equivalence classes: %d, samples: %d -> %s" % (len(by_key), len(geno), args.out))
    for tag_srrs in sorted(by_key.items(), key=lambda kv: -len(kv[1])):
        al, srrs = tag_srrs
        print("  samples %-28s %d alleles: %s" % (",".join(sorted(srrs)), len(al), " ".join(al)))
    untyped = sorted(
        os.path.basename(f)[: -len(".genotype.json")]
        for f in glob.glob(os.path.join(args.hla_dir, "*.genotype.json"))
    )
    untyped = [s for s in untyped if s not in geno]
    if untyped:
        print("[note] %d samples have empty typing and are excluded from prediction: %s" % (len(untyped), ", ".join(untyped)))


# --- subcommand: build the task table ---------------------------------------
def cmd_tasks(args):
    # peptide FASTA source: expanded per sample/group
    if args.mode == "group":
        groups = {}
        with open(args.groups) as fh:
            hdr = fh.readline()
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                groups.setdefault(p[0], {"samples": p[2].split(","), "alleles": p[3].split(",")})
        units = analysis_units_group(args, groups)
    else:
        if not args.hla_dir:
            sys.exit("[ERR] --mode sample requires --hla-dir")
        geno = load_genotypes(args.hla_dir)
        if not geno:
            sys.exit("[ERR] no valid genotypes (%s/*.genotype.json)" % args.hla_dir)
        units = analysis_units_sample(args, geno)

    rows = []
    for u in units:
        for al in u["alleles"]:
            rows.append((u["tag"], u["fasta"], al, u["n_alleles"], u["detail"]))

    if not rows:
        sys.exit("[ERR] task table is empty: check the stage2 peptide FASTA and the typing results")

    os.makedirs(os.path.dirname(os.path.abspath(args.task_out)) or ".", exist_ok=True)
    with open(args.task_out, "w") as fh:
        fh.write("tag\tfasta\tallele\tn_alleles\tdetail\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    n_tags = len({r[0] for r in rows})
    print("task entries: %d (%d prediction units), written to %s" % (len(rows), n_tags, args.task_out))


def analysis_units_group(args, groups):
    """group mode: one prediction unit per (comparison x group).

    Samples in the same group share a genotype -> they use the same allele set; the peptide sequences
    come from that comparison's JCAST output (aggregated per comparison, not per-sample -- a
    limitation imposed by the shape of our data, which must be noted in the report).
    """
    units = []
    for cmp_dir in sorted(glob.glob(os.path.join(args.stage2_dir, "*"))):
        if not os.path.isdir(cmp_dir):
            continue
        cmp = os.path.basename(cmp_dir)
        for psq in args.psq.split():
            # stage2 results live in the jcast_<timestamp>/ subdirectory
            for f in sorted(glob.glob(os.path.join(cmp_dir, "*", psq))):
                if not os.path.getsize(f):
                    continue
                rel_from_work = f
                for tag, g in sorted(groups.items()):
                    units.append({
                        "tag": "%s__%s_%s" % (cmp, tag, psq[:-6]),
                        "fasta": rel_from_work,
                        "alleles": g["alleles"],
                        "n_alleles": len(g["alleles"]),
                        "detail": "%s|%s" % (",".join(g["samples"]), cmp),
                    })
    return units


def analysis_units_sample(args, geno):
    """sample mode: one prediction unit per (comparison x sample); each sample must have its own FASTA."""
    units = []
    tmpl = args.fasta_template
    if not tmpl:
        sys.exit("[ERR] --mode sample requires --fasta-template (containing a {sample} placeholder)")
    for cmp_dir in sorted(glob.glob(os.path.join(args.stage2_dir, "*"))):
        if not os.path.isdir(cmp_dir):
            continue
        cmp = os.path.basename(cmp_dir)
        for srr, alleles in sorted(geno.items()):
            f = tmpl.format(compare=cmp, sample=srr)
            if not os.path.exists(f):
                sys.exit("[ERR] sample mode is missing the peptide FASTA for %s: %s\n"
                         "      split the stage2 results per sample first (or use --mode group)" % (srr, f))
            units.append({"tag": "%s__%s" % (cmp, srr), "fasta": f,
                          "alleles": alleles, "n_alleles": len(alleles),
                          "detail": srr})
    return units


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    g = sub.add_parser("groups", help="group by genotype equivalence class")
    g.add_argument("--hla-dir", required=True)
    g.add_argument("--out", required=True)
    g.set_defaults(func=cmd_groups)

    t = sub.add_parser("tasks", help="build the NetMHCpan task table")
    t.add_argument("--mode", choices=["group", "sample"], default="group")
    t.add_argument("--stage2-dir", required=True)
    t.add_argument("--psq", default="psq_T1.fasta psq_T2.fasta")
    t.add_argument("--groups", help="genotype_groups.tsv (group mode)")
    t.add_argument("--hla-dir", help="hla directory (sample mode)")
    t.add_argument("--fasta-template", help="FASTA path template for sample mode")
    t.add_argument("--task-out", required=True)
    t.set_defaults(func=cmd_tasks)

    args = ap.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()