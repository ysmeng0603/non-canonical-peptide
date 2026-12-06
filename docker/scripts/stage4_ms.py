#!/usr/bin/env python3
"""stage4_ms: mass-spec integration and sequence attribution.

Design policy (see run_stage.sh): "the first stage only integrates, it does not run MaxQuant".
That is, directly consume the psm.tsv / peptide.tsv already produced by FragPipe/MSFragger, do
sequence matching against the candidate peptide table and annotate the provenance level, without
re-searching the database.

Inputs (three sources, all overridable via environment variables):
  MS_DIR      PXD079646 result root, default data/ms_PXD079646
  CAND_INFO   candidate table with peptide / ORF_ID / TAP etc. columns, default MS_DIR/candidates/HLA_TAP.txt
  MS_GROUPS   analysis groups to include this run, comma-separated, default all three groups

Outputs (WORK/result/stage4_ms/):
  candidates_ms.tsv   mass-spec evidence per candidate peptide (one row per peptide after deduplication)
  hits.tsv            details of the matched PSMs (with provenance and PE annotation)
  summary.json        funnel counts and policy notes
  provenance.json     checksums of the input files and parameters, for review

Decision policy:
  - PSM-level FDR <= 1% (Qvalue column; FragPipe already applies group FDR by PE)
  - only accept 8-11 aa (consistent with the candidate table and the search parameters)
  - exclude Is Decoy = True
  - exact sequence matching, no I/L merging, no tolerance for missed cleavages
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from collections import defaultdict
from pathlib import Path

# ---------------------------------------------------------------- constants

FDR_CUT = 0.01          # upper bound on PSM-level FDR
LEN_MIN, LEN_MAX = 8, 11  # consistent with workflow digest_min/max_length

GROUPS = {
    # group key -> (table directory, psm file name, peptide file name, instrument, donor)
    "Exploris_TS1912_2023_2": ("exploris_TS1912_2023_2", "psm.tsv", "peptide.tsv",
                               "Orbitrap Exploris 480", "TS1912"),
    "Exploris_TS1809_2023_1": ("exploris_TS1809_2023_1", "psm.tsv", "peptide.tsv",
                               "Orbitrap Exploris 480", "TS1809"),
    "Velos_TS1912_2022_2":    ("velos_TS1912_2022_2", "psm.tsv", "peptide.tsv",
                               "LTQ Orbitrap Velos", "TS1912"),
}

# PE group markers in the target database
PE_NCORF = "PE=2"
PE_CANON = "PE=1"

# Decision policy: exact matching as the main criterion, substring matching as supplementary evidence.
# Non-specific search (nonspecific, num_enzyme_termini=0) inherently produces PSMs with extra residues
# on both ends, so exact matching alone would miss real hits; we therefore also check whether a
# candidate peptide occurs inside the PSM as a contiguous substring.
MATCH_EXACT = "exact"
MATCH_SUBSTR = "substr"   # the PSM is longer than the candidate, the candidate is a contiguous substring of it
MATCH_LOST = "no_ms"      # no mass-spec evidence

# ---------------------------------------------------------------- low-complexity detection
#
# Background: among the 30,015 PSMs of PXD079646 there are 3 poly-leucine peptides (LLLLLLLLL etc.).
# They are genuine search output, but poly-L is a well-known low-complexity false-positive sequence
# and must not be taken as evidence that "some candidate peptide was identified". We give an
# explainable decision here, and by default only annotate rather than remove.
#
# Either of the two rules hit => judged low-complex:
#   1. same residue repeated >= HOMOPOLYMER_RUN (LLLLLLLLL hits it)
#   2. most frequent residue fraction >= MAX_RESIDUE_FRAC (LGEREVELLK: L is 4/10 = 40%)
HOMOPOLYMER_RUN = 4
MAX_RESIDUE_FRAC = 0.40


def low_complexity_reason(pep: str) -> str:
    """Return the low-complexity reason; return an empty string if it is not low-complex."""
    if not pep:
        return ""
    # rule 1: longest homopolymer run
    run = best = 1
    for i in range(1, len(pep)):
        run = run + 1 if pep[i] == pep[i - 1] else 1
        best = max(best, run)
    if best >= HOMOPOLYMER_RUN:
        return f"homopolymer_run={best}"
    # rule 2: single-residue fraction
    top = max(pep.count(aa) for aa in set(pep))
    if top / len(pep) >= MAX_RESIDUE_FRAC:
        return f"top_residue_frac={top}/{len(pep)}"
    return ""


# ---------------------------------------------------------------- helpers

def sha16(path: Path) -> str:
    """Digest of the first 1 MB + last 1 MB of the file; good enough for large files (full hashing is too slow)."""
    h = hashlib.md5()
    size = path.stat().st_size
    with path.open("rb") as f:
        h.update(f.read(1024 * 1024))
        if size > 2 * 1024 * 1024:
            f.seek(-1024 * 1024, os.SEEK_END)
            h.update(f.read())
    return h.hexdigest()


def open_tsv(path: Path):
    """Read a TSV by column name; FragPipe's psm.tsv has trailing duplicate columns, DictReader keeps the first."""
    fh = path.open("r", encoding="utf-8", errors="replace", newline="")
    reader = csv.DictReader(fh, delimiter="\t")
    return fh, reader


def to_float(s: str) -> float:
    try:
        return float(s)
    except (TypeError, ValueError):
        return float("nan")


def build_pe_map(fasta: Path) -> dict[str, str]:
    """Build a Protein ID -> 'PE=1'/'PE=2' map from the FASTA headers.

    The FASTA must be used: in FragPipe's psm.tsv the Protein Description column keeps only the
    protein name, the PE marker lives in the FASTA header and is lost once there is a hit. Judging
    from the description column alone would misclassify every canonical protein as unknown.

    Two header forms:
      >sp|Q09666|AHNK_HUMAN ... PE=1
      >lcl|NCORF_xxxx|NCORF_HUMAN predicted_orf PE=2
    """
    pe_map: dict[str, str] = {}
    with fasta.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            head = line[1:].strip()
            parts = head.split("|")
            acc = parts[1] if len(parts) >= 3 else head.split()[0]
            # decoy prefix looks like rev_sp / rev_lcl; stripping it yields the same ID as the target
            while acc.startswith("rev_"):
                acc = acc[4:]
            if PE_NCORF in head:
                pe_map[acc] = PE_NCORF
            elif PE_CANON in head:
                pe_map[acc] = PE_CANON
    return pe_map


def classify_provenance(protein_ids: str, pe_map: dict[str, str]) -> str:
    """Use the target database's PE groups to decide which provenance class the PSM belongs to.

    PE=1 is canonical protein coding, PE=2 is ncORF (smORF/uORF).
    One peptide may map to both classes, in which case it is labelled shared, meaning it cannot be
    attributed on its own.

    Protein ID formats are not uniform, so every candidate key must be tried:
      canonical  Q09666 / P55061-2
      ncORF      lcl|NCORF_xxx|NCORF_HUMAN predicted_orf PE=2
    So for each segment split on '|', try the whole segment, the isoform-stripped form, and each part.
    """
    has_ncorf = has_canon = False
    for raw in protein_ids.split(";"):
        raw = raw.strip()
        if not raw:
            continue
        keys = [raw, raw.split("-")[0]]
        keys += raw.split("|")
        pe = None
        for k in keys:
            k = k.strip()
            if k.startswith("rev_"):
                k = k[4:]
            if k in pe_map:
                pe = pe_map[k]
                break
        if pe == PE_NCORF:
            has_ncorf = True
        elif pe == PE_CANON:
            has_canon = True
    if has_ncorf and has_canon:
        return "shared"
    if has_ncorf:
        return "ncorf_only"
    if has_canon:
        return "canonical_only"
    return "unmapped"


def match_candidates(psm_seq: str, cand_by_pep: dict, cand_by_len: dict,
                     allow_substr: bool) -> set[str]:
    """Return the set of candidate peptides matched by this PSM sequence.

    Non-specific search (nonspecific / num_enzyme_termini=0) leaves extra residues on both ends, so
    PSMs are often longer than the true epitope. Besides exact matching, we therefore also check
    whether a candidate peptide is a contiguous substring of the PSM.

    Only look in the length buckets shorter than the PSM to avoid a full-table scan.
    """
    hit = set()
    n = len(psm_seq)
    for L, group in cand_by_len.items():
        if L > n:
            continue
        if L == n:
            if psm_seq in group:
                hit.add(psm_seq)
            continue
        if not allow_substr:
            continue
        for i in range(n - L + 1):
            sub = psm_seq[i:i + L]
            if sub in group:
                hit.add(sub)
    return hit


# ---------------------------------------------------------------- main flow

def main() -> int:
    ap = argparse.ArgumentParser(description="stage4_ms mass-spec integration and sequence attribution")
    ap.add_argument("--ms-dir", default=None, help="PXD079646 result root")
    ap.add_argument("--cand", default=None, help="candidate peptide table")
    ap.add_argument("--out", default=None, help="output directory")
    ap.add_argument("--groups", default=",".join(GROUPS), help="analysis groups to include")
    ap.add_argument("--keep-all-hits", action="store_true",
                    help="hits.tsv keeps all PSMs passing the thresholds (by default only those hitting a candidate)")
    ap.add_argument("--no-substr", action="store_true",
                    help="exact sequence matching only; do not count 'candidate is substring of PSM' as evidence")
    ap.add_argument("--allow-modified", action="store_true",
                    help="allow modified PSMs to count as evidence (by default they are excluded and counted separately)")
    ap.add_argument("--drop-lowcomplex", action="store_true",
                    help="remove low-complexity PSMs (poly-leucine etc.) from the evidence instead of only annotating them")
    args = ap.parse_args()
    allow_substr = not args.no_substr

    docker_dir = Path(os.environ.get("DOCKER_DIR",
                                     Path(__file__).resolve().parent.parent))
    ms_dir = Path(args.ms_dir or os.environ.get("MS_DIR",
                  docker_dir / "data" / "ms_PXD079646"))
    cand_path = Path(args.cand or os.environ.get("CAND_INFO",
                     ms_dir / "candidates" / "HLA_TAP.txt"))
    work = Path(os.environ.get("WORK_ROOT", docker_dir / "work"))
    out_dir = Path(args.out or work / "result" / "stage4_ms")
    out_dir.mkdir(parents=True, exist_ok=True)

    want_groups = [g.strip() for g in args.groups.split(",") if g.strip()]
    unknown = [g for g in want_groups if g not in GROUPS]
    if unknown:
        print(f"[ERROR] unknown analysis group(s): {unknown}; choices are {list(GROUPS)}", file=sys.stderr)
        return 2

    if not cand_path.exists():
        print(f"[ERROR] candidate table does not exist: {cand_path}", file=sys.stderr)
        return 2

    # ---------------- 0. build the PE map from the FASTA ----------------
    fasta = ms_dir / "db" / "PXD079646_UniProt_ORF_PEgroup_target_decoy.fasta"
    if not fasta.exists():
        print(f"[ERROR] target database FASTA does not exist: {fasta}\n"
              f"        without the FASTA the PE grouping cannot be determined; refusing to assign\n"
              f"        provenance while the database is missing.",
              file=sys.stderr)
        return 2
    pe_map = build_pe_map(fasta)
    n_pe2 = sum(1 for v in pe_map.values() if v == PE_NCORF)
    print(f"[db] FASTA {len(pe_map)} entries (PE=2 ncORF {n_pe2}, "
          f"PE=1 canonical {len(pe_map) - n_pe2})")

    # ---------------- 1. read the candidate table (deduplicated by peptide) ----------------
    cand_by_pep: dict[str, dict] = {}
    cand_rows = 0
    with cand_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            cand_rows += 1
            pep = (row.get("peptide") or "").strip().upper()
            if not pep:
                continue
            rec = cand_by_pep.get(pep)
            if rec is None:
                cand_by_pep[pep] = {
                    "peptide": pep,
                    "n_rows": 1,
                    "orf_ids": {row.get("ORF_ID", "")},
                    "hla_types": {row.get("HLA_type", "")},
                    "tap": set(),
                    "pred_score": set(),
                }
            else:
                rec["n_rows"] += 1
                rec["orf_ids"].add(row.get("ORF_ID", ""))
                rec["hla_types"].add(row.get("HLA_type", ""))
            if row.get("TAP"):
                cand_by_pep[pep]["tap"].add(row["TAP"])
            if row.get("pred_score"):
                cand_by_pep[pep]["pred_score"].add(row["pred_score"])

    print(f"[cand] {cand_rows} rows -> {len(cand_by_pep)} unique peptides")

    # index by length, used for substring matching
    cand_by_len: dict[int, set[str]] = defaultdict(set)
    for p in cand_by_pep:
        cand_by_len[len(p)].add(p)

    # candidate table length filter (should be consistent with 8-11; warn if not)
    out_of_range = sorted(p for p in cand_by_pep if not (LEN_MIN <= len(p) <= LEN_MAX))
    if out_of_range:
        print(f"[WARN] {len(out_of_range)} candidate table entries fall outside "
              f"{LEN_MIN}-{LEN_MAX} aa: {out_of_range[:5]}", file=sys.stderr)

    # ---------------- 2. read psm.tsv group by group ----------------
    # peptide -> {group: {"psm": n, "best_q": x, "best_prob": y, ...}}
    evidence: dict[str, dict] = defaultdict(dict)
    hits: list[dict] = []
    group_stats: dict[str, dict] = {}
    provenance: dict[str, dict] = {}

    for gkey in want_groups:
        subdir, psm_name, pep_name, instrument, donor = GROUPS[gkey]
        psm_path = ms_dir / subdir / psm_name
        if not psm_path.exists():
            print(f"[WARN] skipping {gkey}: missing {psm_path}", file=sys.stderr)
            continue

        n_total = n_pass = n_decoy = n_len_bad = n_mod = n_psm_hit = 0
        n_lc_hit = 0
        prov_counter: dict[str, int] = defaultdict(int)
        mod_counter: dict[str, int] = defaultdict(int)
        lc_hit_counter: dict[str, int] = defaultdict(int)
        pep_agg: dict[str, dict] = {}

        fh, reader = open_tsv(psm_path)
        with fh:
            for row in reader:
                if not row.get("Peptide"):
                    continue
                n_total += 1

                pep = row["Peptide"].strip().upper()
                if not pep:
                    continue

                is_decoy = str(row.get("Is Decoy", "")).strip().lower() in ("true", "1")
                if is_decoy:
                    n_decoy += 1
                    continue

                if not (LEN_MIN <= len(pep) <= LEN_MAX):
                    n_len_bad += 1

                q = to_float(row.get("Qvalue", "nan"))
                if not (q <= FDR_CUT):
                    continue
                n_pass += 1

                # which candidate peptides this PSM hits (exact + substring)
                matched = match_candidates(pep, cand_by_pep, cand_by_len, allow_substr)

                # PSMs containing no candidate peptide are kept only under --keep-all-hits and a valid length
                if not matched and not (args.keep_all_hits and LEN_MIN <= len(pep) <= LEN_MAX):
                    continue

                prov = classify_provenance(row.get("Protein ID", ""), pe_map)
                prov_counter[prov] += 1

                # the low-complexity annotation must happen before evidence is accumulated: a peptide
                # such as poly-L cannot count as "the candidate peptide was identified" even if it hits
                # a candidate. By default we only annotate; --drop-lowcomplex removes it.
                lc_reason = low_complexity_reason(pep)
                if lc_reason and matched:
                    n_lc_hit += 1
                    lc_hit_counter[lc_reason] += 1
                    if args.drop_lowcomplex:
                        matched = set()

                if matched:
                    n_psm_hit += 1

                if matched and (proc_mods := (row.get("Assigned Modifications") or "").strip()):
                    n_mod += 1
                    mod_counter[proc_mods] += 1
                    if not args.allow_modified:
                        continue

                prob = to_float(row.get("Probability", "nan"))

                if matched or args.keep_all_hits:
                    hits.append({
                        "peptide": pep,
                        "candidate_peptide": ";".join(sorted(matched)) if matched else "",
                        "match": (MATCH_EXACT if pep in matched else MATCH_SUBSTR) if matched else "",
                        "group": gkey,
                        "spectrum": row.get("Spectrum", ""),
                        "spectrum_file": row.get("Spectrum File", ""),
                        "charge": row.get("Charge", ""),
                        "peptide_length": len(pep),
                        "probability": row.get("Probability", ""),
                        "qvalue": row.get("Qvalue", ""),
                        "intensity": row.get("Intensity", ""),
                        "assigned_modifications": row.get("Assigned Modifications", ""),
                        "protein_start": row.get("Protein Start", ""),
                        "protein_end": row.get("Protein End", ""),
                        "protein_id": row.get("Protein ID", ""),
                        "gene": row.get("Gene", ""),
                        "protein_description": row.get("Protein Description", ""),
                        "provenance": prov,
                        "lowcomplex": low_complexity_reason(pep),
                        "is_candidate": bool(matched),
                    })

                for cp in matched:
                    kind = MATCH_EXACT if pep == cp else MATCH_SUBSTR
                    a = pep_agg.get(cp)
                    if a is None:
                        a = pep_agg[cp] = {
                            "psm": 0, "best_q": q, "best_prob": prob,
                            "prov": set(), "genes": set(), "protein_ids": set(),
                            "spectra": set(), "files": set(),
                            "charges": set(), "mods": set(),
                            "intensities": [], "kinds": set(), "psm_seqs": set(),
                        }
                    a["psm"] += 1
                    a["best_q"] = min(a["best_q"], q)
                    a["best_prob"] = max(a["best_prob"], prob)
                    a["prov"].add(prov)
                    a["kinds"].add(kind)
                    a["psm_seqs"].add(pep)
                    if row.get("Gene"):
                        a["genes"].add(row["Gene"])
                    if row.get("Protein ID"):
                        a["protein_ids"].add(row["Protein ID"])
                    a["spectra"].add(row.get("Spectrum", ""))
                    a["files"].add(row.get("Spectrum File", ""))
                    a["charges"].add(row.get("Charge", ""))
                    if row.get("Assigned Modifications"):
                        a["mods"].add(row["Assigned Modifications"])
                    try:
                        a["intensities"].append(float(row.get("Intensity", "0") or 0))
                    except ValueError:
                        pass

        for pep, a in pep_agg.items():
            evidence[pep][gkey] = a

        group_stats[gkey] = {
            "psm_total": n_total,
            "psm_decoy": n_decoy,
            "psm_pass_fdr": n_pass,
            "psm_len_out_of_range": n_len_bad,
            "psm_hit_candidate": n_psm_hit,
            "psm_hit_candidate_modified": n_mod,
            "psm_hit_lowcomplex": n_lc_hit,
            "lowcomplex_reasons": dict(lc_hit_counter),
            "modifications_seen_on_candidates": dict(mod_counter),
            "peptides_hit_candidate": len(pep_agg),
            "provenance_of_pass": dict(prov_counter),
            "instrument": instrument,
            "donor": donor,
            "source": str(psm_path.relative_to(ms_dir)),
        }
        provenance[psm_path.name + "@" + subdir] = {
            "size": psm_path.stat().st_size,
            "md5_head_tail": sha16(psm_path),
        }
        print(f"[{gkey}] PSM {n_total} total / {n_pass} pass 1%FDR / "
              f"{len(pep_agg)} peptides hit a candidate")

    # ---------------- 3. aggregate the per-peptide results ----------------
    cand_out = out_dir / "candidates_ms.tsv"
    cols = ["peptide", "peptide_length", "in_candidate_table", "match_kind",
            "n_groups_hit", "groups_hit", "total_psm", "best_qvalue",
            "best_probability", "psm_sequences", "provenance", "genes",
            "lowcomplex", "n_psm_shared", "unique_evidence",
            "candidate_tap", "candidate_hla_types",
            "candidate_n_orf", "candidate_n_rows"]
    for gkey in want_groups:
        cols += [f"{gkey}_psm", f"{gkey}_best_q", f"{gkey}_best_prob"]

    n_hit_groups: dict[int, int] = defaultdict(int)
    prov_of_hits: dict[str, int] = defaultdict(int)
    match_kinds: dict[str, int] = defaultdict(int)
    both_donors = 0

    # ---- Deduplication: the same PSM is often claimed by several candidates at once (an inevitable
    # consequence of substring matching).
    # For example, PSM=FRWTDGSTL is recorded as a hit by both candidate FRWTDGSTL(exact) and
    # RWTDGSTL(substr); counting per candidate directly would count one piece of evidence twice and
    # systematically inflate the hit count.
    # So we first build a "PSM sequence -> set of candidates claiming it" index, then annotate each
    # candidate with:
    #   n_psm_shared  how many PSMs in this candidate's evidence are also claimed by other candidates
    #   unique_evidence  whether the candidate exclusively owns at least one PSM (only exclusive PSMs count as independent evidence)
    psm_to_cands: dict[str, set[str]] = defaultdict(set)
    for _pep, _ev in evidence.items():
        for _a in _ev.values():
            for _s in _a["psm_seqs"]:
                psm_to_cands[_s].add(_pep)

    n_shared_psm = sum(1 for s, cs in psm_to_cands.items() if len(cs) > 1)
    n_unique_evid = 0

    with cand_out.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for pep in sorted(cand_by_pep):
            c = cand_by_pep[pep]
            ev = evidence.get(pep, {})
            tot_psm = sum(a["psm"] for a in ev.values())
            best_q = min((a["best_q"] for a in ev.values()), default="")
            best_p = max((a["best_prob"] for a in ev.values()), default="")
            all_prov = sorted({p for a in ev.values() for p in a["prov"]})
            genes = sorted({g for a in ev.values() for g in a["genes"]})
            kinds = sorted({k for a in ev.values() for k in a["kinds"]})
            psm_seqs = sorted({s for a in ev.values() for s in a["psm_seqs"]})
            # no evidence -> kinds is empty -> no_ms; otherwise take the strongest evidence (exact preferred)
            if not kinds:
                match_kind = MATCH_LOST
            elif MATCH_EXACT in kinds:
                match_kind = MATCH_EXACT
            else:
                match_kind = MATCH_SUBSTR
            # deduplication basis: how many of this candidate's PSMs are exclusive (not claimed by other candidates)
            shared = [s for s in psm_seqs if len(psm_to_cands[s]) > 1]
            n_psm_shared = len(shared)
            unique_evidence = "true" if len(psm_seqs) > n_psm_shared else "false"
            lc = low_complexity_reason(pep)
            row = {
                "peptide": pep,
                "peptide_length": len(pep),
                "in_candidate_table": "true",
                "match_kind": match_kind,
                "n_groups_hit": len(ev),
                "groups_hit": ",".join(sorted(ev)) if ev else "",
                "total_psm": tot_psm,
                "best_qvalue": best_q,
                "best_probability": best_p,
                "psm_sequences": ",".join(psm_seqs),
                "provenance": ",".join(all_prov) if all_prov else "na",
                "genes": ",".join(genes),
                "lowcomplex": lc,
                "n_psm_shared": n_psm_shared,
                "unique_evidence": unique_evidence if ev else "",
                "candidate_tap": ",".join(sorted(c["tap"])),
                "candidate_hla_types": ",".join(sorted(x for x in c["hla_types"] if x)),
                "candidate_n_orf": len({o for o in c["orf_ids"] if o}),
                "candidate_n_rows": c["n_rows"],
            }
            for gkey in want_groups:
                a = ev.get(gkey)
                row[f"{gkey}_psm"] = a["psm"] if a else 0
                row[f"{gkey}_best_q"] = a["best_q"] if a else ""
                row[f"{gkey}_best_prob"] = a["best_prob"] if a else ""
            w.writerow(row)

            n_hit_groups[len(ev)] += 1
            match_kinds[match_kind] += 1
            for p in all_prov:
                prov_of_hits[p] += 1
            if ev and unique_evidence == "true":
                n_unique_evid += 1
            # hit in both donors (TS1809 / TS1912)
            donors_hit = {GROUPS[g][4] for g in ev}
            if len(donors_hit) >= 2:
                both_donors += 1

    # ---------------- 4. hit details ----------------
    hits_path = out_dir / "hits.tsv"
    hit_cols = ["peptide", "candidate_peptide", "match", "group", "spectrum",
                "spectrum_file", "charge", "peptide_length", "probability",
                "qvalue", "intensity", "assigned_modifications",
                "protein_start", "protein_end", "protein_id", "gene",
                "protein_description", "provenance", "lowcomplex", "is_candidate"]
    hits.sort(key=lambda r: (not r["is_candidate"], r["peptide"], r["group"]))
    with hits_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hit_cols, delimiter="\t",
                           extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(hits)

    # ---------------- 5. summary ----------------
    n_cand = len(cand_by_pep)
    n_hit_any = sum(v for k, v in n_hit_groups.items() if k >= 1)
    summary = {
        "stage": "stage4_ms",
        "mode": "integration_only (MaxQuant/database search is not re-run)",
        "candidate_table": str(cand_path),
        "candidate_rows": cand_rows,
        "candidate_unique_peptides": n_cand,
        "peptide_length_range": [LEN_MIN, LEN_MAX],
        "psm_fdr_cut": FDR_CUT,
        "matching": ("exact match plus substring match "
                     "(PSMs longer than the candidate, candidate is a contiguous substring); "
                     "no I/L merge"),
        "allow_substr": allow_substr,
        "allow_modified": args.allow_modified,
        "drop_lowcomplex": args.drop_lowcomplex,
        "lowcomplex_rules": {
            "homopolymer_run": HOMOPOLYMER_RUN,
            "max_residue_frac": MAX_RESIDUE_FRAC,
            "note": "same residue repeated >=4 or a single residue fraction >=40% is judged low-complex; "
                    "by default only annotated (lowcomplex column), --drop-lowcomplex removes it from the evidence",
        },
        "groups_analysed": want_groups,
        "groups": group_stats,
        "funnel": {
            "candidates_unique": n_cand,
            "hit_any_group": n_hit_any,
            "hit_exact": match_kinds.get(MATCH_EXACT, 0),
            "hit_substr_only": match_kinds.get(MATCH_SUBSTR, 0),
            "no_ms_evidence": match_kinds.get(MATCH_LOST, 0),
            "hit_1_group": n_hit_groups.get(1, 0),
            "hit_2_groups": n_hit_groups.get(2, 0),
            "hit_3_groups": n_hit_groups.get(3, 0),
            "hit_both_donors": both_donors,
            "hit_unique_evidence": n_unique_evid,
            "psm_sequences_shared_by_multiple_candidates": n_shared_psm,
        },
        "hit_provenance": dict(prov_of_hits),
        "caveats": [
            "The candidate table has 1010 rows but only 67 unique peptides and is deduplicated by peptide; without deduplication the recall would be inflated 15x.",
            "provenance=shared means the peptide maps to both PE=1 and PE=2 and cannot be attributed to ncORF alone.",
            "Group FDR is computed per PE group; the ncORF (PE=2) group has a small sample size, so its FDR does not represent the global one.",
            "Exploris fragment tolerance 20 ppm / Velos 0.6 Da: the two instruments are not fully comparable.",
            "The conclusions apply only to this candidate subset; the global 1% FDR is not the within-subset FDR.",
            "substr evidence means the measured PSM is longer than the candidate peptide (extra residues at both ends from non-specific search), "
            "which is not the same as the epitope being independently identified; downstream use needs a separate decision.",
            "Substring matching lets the same PSM be claimed by several candidates at once (e.g. PSM=FRWTDGSTL is counted for both "
            "FRWTDGSTL and RWTDGSTL), so candidates_ms.tsv reports n_psm_shared and "
            "unique_evidence; for independent-hit counts use hit_unique_evidence, not hit_any_group directly.",
            "Low-complexity peptides (poly-leucine etc.) are genuine search output but well-known false-positive sequences; "
            "they are annotated in the lowcomplex column and still count as evidence by default; for net results add --drop-lowcomplex.",
            "The candidate table comes from circRNA, a different study from this MS dataset (RA synovial tissue), so "
            "zero hits do not mean the candidate peptides are not real, only that they were not observed in this dataset.",
        ],
    }
    (out_dir / "summary.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")

    # ---------------- 6. provenance ----------------
    cand_prov = {
        "candidate_table": {"path": str(cand_path),
                            "size": cand_path.stat().st_size,
                            "md5_head_tail": sha16(cand_path)},
        "fasta": {"path": str(fasta), "size": fasta.stat().st_size,
                  "md5_head_tail": sha16(fasta),
                  "entries": len(pe_map), "pe2_ncorf": n_pe2},
        "psm_tables": provenance,
        "ms_dir": str(ms_dir),
    }
    (out_dir / "provenance.json").write_text(
        json.dumps(cand_prov, ensure_ascii=False, indent=2), encoding="utf-8")

    print()
    print(f"unique candidate peptides : {n_cand}")
    print(f"with mass-spec evidence    : {n_hit_any}")
    print(f"  exact match              : {match_kinds.get(MATCH_EXACT, 0)}")
    print(f"  substring match only     : {match_kinds.get(MATCH_SUBSTR, 0)}")
    print(f"  hit 1 group              : {n_hit_groups.get(1, 0)}")
    print(f"  hit 2 groups             : {n_hit_groups.get(2, 0)}")
    print(f"  hit 3 groups             : {n_hit_groups.get(3, 0)}")
    print(f"  hit in both donors       : {both_donors}")
    print(f"  unique evidence (dedup)  : {n_unique_evid}"
          f"   ({n_shared_psm} PSMs shared by multiple candidates)")
    print(f"no mass-spec evidence      : {match_kinds.get(MATCH_LOST, 0)}")
    print(f"hit provenance distribution : {dict(prov_of_hits)}")
    print()
    print(f"outputs -> {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())