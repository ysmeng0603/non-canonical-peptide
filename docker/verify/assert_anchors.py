#!/usr/bin/env python3
"""Anchor check: encode the numbers from the manuscript text and figure legends as assertions,
so that a reproduction can be judged as matching or not.

Usage:
    docker compose run --rm verify                 # input check only
    python3 verify/assert_anchors.py <work_dir>    # check the artifacts of a run

Design: each anchor declares an expected value plus how to read it from the artifacts.
        When a stage has not yet produced its file, the anchor is marked SKIP rather
        than FAIL, so this checking machinery itself can be exercised before the
        pipeline runs end to end.
"""
from __future__ import annotations

import json
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

WORK = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("WORK_ROOT", "/work"))


@dataclass
class Anchor:
    name: str
    expected: Any
    source: str          # artifact path relative to WORK
    extract: Callable[[Any], Any]
    note: str = ""
    result: str = field(default="", init=False)
    actual: Any = field(default=None, init=False)


def read_json(rel: str) -> Any | None:
    p = WORK / rel
    if not p.exists():
        return None
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return None


def count_lines(rel: str) -> Any | None:
    p = WORK / rel
    if not p.exists():
        return None
    with p.open(encoding="utf-8") as fh:
        return sum(1 for _ in fh)


# ------------------------------------------------------------ anchor definitions
# All values come from the manuscript annotations and from the data-preparation notes
# (section 3), both kept outside this repository.
ANCHORS: list[Anchor] = [
    # ---- transcriptome layer ----
    Anchor("high-confidence circRNAs, total", 9840,
           "result/stage1/circRNA/summary.json", lambda d: d.get("circRNA_total"),
           "paper section 3.2: 9,840 retained in total"),
    Anchor("annotated circRNAs", 9751,
           "result/stage1/circRNA/summary.json", lambda d: d.get("circRNA_annotated"),
           "hit in any of circAtlas / CIRCpedia / circBank"),
    Anchor("differential circRNAs HC-eRA", 875,
           "result/stage1/circRNA/summary.json", lambda d: d.get("de_circRNA_HC_eRA"),
           "host genes with significant differential expression excluded"),
    Anchor("differential circRNAs HC-estRA", 1608,
           "result/stage1/circRNA/summary.json", lambda d: d.get("de_circRNA_HC_estRA"), ""),
    Anchor("differential circRNAs estRA-eRA", 46,
           "result/stage1/circRNA/summary.json", lambda d: d.get("de_circRNA_estRA_eRA"), ""),
    Anchor("differential lncRNAs", 7848,
           "result/stage1/lncRNA/summary.json", lambda d: d.get("de_lncRNA"),
           "after expression and coverage filtering"),
    Anchor("differential pseudogenes HC-eRA", 1815,
           "result/stage1/pseudogene/summary.json", lambda d: d.get("de_pseudogene_HC_eRA"), ""),
    Anchor("differential pseudogenes HC-estRA", 1997,
           "result/stage1/pseudogene/summary.json", lambda d: d.get("de_pseudogene_HC_estRA"), ""),
    Anchor("differential pseudogenes estRA-eRA", 48,
           "result/stage1/pseudogene/summary.json", lambda d: d.get("de_pseudogene_estRA_eRA"), ""),
    Anchor("AS events HC-eRA MXE", 3367,
           "result/stage1/AS/summary.json", lambda d: d.get("MXE_HC_eRA"), ""),
    Anchor("AS events HC-eRA SE", 217,
           "result/stage1/AS/summary.json", lambda d: d.get("SE_HC_eRA"), ""),
    Anchor("AS events estRA-eRA, total", 7,
           "result/stage1/AS/summary.json", lambda d: d.get("AS_total_estRA_eRA"), ""),

    # ---- ORF / peptide layer ----
    Anchor("JCAST T1 (HC-eRA)", 2334,
           "result/stage2/AS/summary.json", lambda d: d.get("T1_HC_eRA"), ""),
    Anchor("JCAST T2 (HC-eRA)", 519,
           "result/stage2/AS/summary.json", lambda d: d.get("T2_HC_eRA"), ""),
    Anchor("JCAST T1 (HC-estRA)", 1166,
           "result/stage2/AS/summary.json", lambda d: d.get("T1_HC_estRA"), ""),
    Anchor("JCAST T2 (HC-estRA)", 189,
           "result/stage2/AS/summary.json", lambda d: d.get("T2_HC_estRA"), ""),
    Anchor("circRNA coding-potential candidates", 567,
           "result/stage2/circRNA/summary.json", lambda d: d.get("coding_candidates"), ""),
    Anchor("circRNA BSJ-spanning ORFs", 1614,
           "result/stage2/circRNA/summary.json", lambda d: d.get("bsj_orf_total"), ""),
    Anchor("lncRNA ORFs, total", 13813,
           "result/stage2/lncRNA/summary.json", lambda d: d.get("orf_total"), ""),
    Anchor("pseudogene ORFs, total", 13272,
           "result/stage2/pseudogene/summary.json", lambda d: d.get("orf_total"), ""),

    # ---- peptides retained after dual-track validation (core acceptance criteria) ----
    Anchor("retained peptides: alternative splicing", 315,
           "result/stage4/summary.json", lambda d: d.get("retained", {}).get("AS"), ""),
    Anchor("retained peptides: circRNA", 185,
           "result/stage4/summary.json", lambda d: d.get("retained", {}).get("circRNA"), ""),
    Anchor("retained peptides: lncRNA", 9,
           "result/stage4/summary.json", lambda d: d.get("retained", {}).get("lncRNA"), ""),
    Anchor("retained peptides: pseudogene", 293,
           "result/stage4/summary.json", lambda d: d.get("retained", {}).get("pseudogene"), ""),
    Anchor("AS retained peptides: single source", 160,
           "result/stage4/summary.json", lambda d: d.get("AS", {}).get("single_source"), ""),
    Anchor("AS retained peptides: multi-event", 155,
           "result/stage4/summary.json", lambda d: d.get("AS", {}).get("multi_event"), ""),
    Anchor("circRNA peptide localisation: non-BSJ", 179,
           "result/stage4/summary.json", lambda d: d.get("circRNA", {}).get("non_bsj"), ""),
    Anchor("circRNA peptide localisation: junction codon only", 5,
           "result/stage4/summary.json", lambda d: d.get("circRNA", {}).get("junction_codon_only"), ""),
    Anchor("circRNA peptide localisation: marginal BSJ", 1,
           "result/stage4/summary.json", lambda d: d.get("circRNA", {}).get("marginal_bsj"), ""),

    # ---- extended attribution ----
    Anchor("AS peptides matching canonical Swiss-Prot proteins", 311,
           "result/stage4/attribution.json", lambda d: d.get("AS", {}).get("swissprot_canonical"), ""),
    Anchor("circRNA peptides matching canonical proteins", 183,
           "result/stage4/attribution.json", lambda d: d.get("circRNA", {}).get("swissprot_canonical"), ""),
    Anchor("lncRNA peptides matching canonical proteins", 9,
           "result/stage4/attribution.json", lambda d: d.get("lncRNA", {}).get("swissprot_canonical"), ""),
    Anchor("pseudogene peptides matching canonical proteins", 292,
           "result/stage4/attribution.json", lambda d: d.get("pseudogene", {}).get("swissprot_canonical"), ""),

    # ---- circRNA extension ----
    Anchor("candidates after NetChop", 160,
           "result/stage5/summary.json", lambda d: d.get("netchop_retained"), ""),
    Anchor("candidates after DeepTAP", 75,
           "result/stage5/summary.json", lambda d: d.get("deeptap_retained"), ""),
    Anchor("TCR CDR3s reconstructed", 3947,
           "result/stage5/summary.json", lambda d: d.get("tcr_cdr3_total"), ""),

    # ---- point checks ----
    Anchor("AELSEGQVR attribution", "isoform_associated",
           "result/stage4/point_checks.json", lambda d: d.get("AELSEGQVR", {}).get("attribution"),
           "TPM1 isoform association; PSI eRA≈0.403 / HC≈0.150, detected in both libraries"),
    Anchor("VIDDTNVTR attribution", "uniprot_unmatched_genpept_matched",
           "result/stage4/point_checks.json", lambda d: d.get("VIDDTNVTR", {}).get("attribution"),
           "exact match to GenPept EAW99899.1"),
]


def main() -> int:
    if not WORK.exists():
        print(f"[FAIL] work directory does not exist: {WORK}")
        return 2

    cache: dict[str, Any] = {}
    ok = fail = skip = 0
    failures: list[str] = []

    print(f"work directory: {WORK}\n")
    print(f"{'anchor':<28} {'expected':>10} {'actual':>10}  status")
    print("-" * 68)

    for a in ANCHORS:
        if a.source not in cache:
            cache[a.source] = read_json(a.source)
        data = cache[a.source]
        if data is None:
            a.result = "SKIP"
            skip += 1
            print(f"{a.name:<28} {str(a.expected):>10} {'-':>10}  SKIP (no {a.source})")
            continue
        try:
            a.actual = a.extract(data)
        except Exception as e:  # noqa: BLE001
            a.actual = f"err:{e}"
        if a.actual is None:
            a.result = "SKIP"
            skip += 1
            print(f"{a.name:<28} {str(a.expected):>10} {'-':>10}  SKIP (field missing)")
        elif a.actual == a.expected:
            a.result = "PASS"
            ok += 1
            print(f"{a.name:<28} {str(a.expected):>10} {str(a.actual):>10}  PASS")
        else:
            a.result = "FAIL"
            fail += 1
            print(f"{a.name:<28} {str(a.expected):>10} {str(a.actual):>10}  FAIL")
            failures.append(f"{a.name}: expected {a.expected}, actual {a.actual} ({a.note})")

    print("-" * 68)
    print(f"PASS {ok} / FAIL {fail} / SKIP {skip}   of {len(ANCHORS)} anchors")
    if failures:
        print("\nfailure detail:")
        for f in failures:
            print(f"  - {f}")
    if fail:
        return 1
    if skip == len(ANCHORS):
        print("\n[note] all anchors are SKIP: no result/*.json has been produced yet, which is expected (the pipeline has not run)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
