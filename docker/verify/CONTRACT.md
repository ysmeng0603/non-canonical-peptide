# stage4_ms I/O contract

stage4 is the mass-spectrometry integration stage; it **does not re-run the MaxQuant/FragPipe
database search** (see the `stage4` entry in `docker/scripts/run_stage.sh`: "phase 1 integrates
only, does not run MaxQuant"). It consumes completed MS identifications, aligns them against the candidate
peptide table, annotates provenance, and produces an auditable evidence table.

Implementation: `docker/scripts/stage4_ms.sh` (wrapper) -> `docker/scripts/stage4_ms.py` (main logic)

---

## Inputs

| Environment variable | Command line | Default | Required | Description |
|---|---|---|---|---|
| `MS_DIR` | `-m` | `data/ms_PXD079646` | yes | root directory of the PXD079646 results |
| `CAND_INFO` | `-c` | `$MS_DIR/candidates/HLA_TAP.txt` | yes | candidate peptide table |
| `MS_GROUPS` | `-g` | all three groups | no | comma-separated analysis groups |
| `WORK_ROOT` | — | `work/` | no | output root |

### Required files under MS_DIR

```
$MS_DIR/
├── db/PXD079646_UniProt_ORF_PEgroup_target_decoy.fasta   # required: builds the Protein ID -> PE mapping
├── candidates/HLA_TAP.txt                                # default candidate table
├── exploris_TS1912_2023_2/{psm.tsv,peptide.tsv}
├── exploris_TS1809_2023_1/{psm.tsv,peptide.tsv}
└── velos_TS1912_2022_2/{psm.tsv,peptide.tsv}
```

**The FASTA is mandatory; without it the script exits immediately (exit 2).** Reason: the
`Protein Description` column of FragPipe `psm.tsv` keeps only the protein name, while the
PE=1/PE=2 label lives in the FASTA header and is lost once a hit is recorded. Judging by the
description column alone misclassifies every canonical protein as `unknown` (observed: 15,472).

### Required psm.tsv columns

`Peptide`, `Charge`, `Qvalue`, `Is Decoy`, `Intensity`, `Assigned Modifications`,
`Spectrum`, `Spectrum File`, `Protein`, `Protein ID`, `Gene`, `Protein Description`,
`Protein Start`, `Protein End`, `Probability`

> **Columns must be addressed by name, never by index.** The Exploris table has 43 columns and
the Velos table 41 (it lacks `SpectralSim` / `RTScore`), so fixed column indices are off by two
between the two instruments.

### Required candidate table columns

`peptide`, `ORF_ID`, `HLA_type`, `TAP`; `pred_score` is optional.

**The candidate table must be deduplicated by `peptide` before matching.** In practice
`HLA_TAP.txt` holds 1,010 rows but only 67 unique peptides; without deduplication the recall
is inflated roughly 15-fold.

---

## Outputs (`$WORK_ROOT/result/stage4_ms/`)

### candidates_ms.tsv

One row per candidate peptide (67 rows after deduplication), keyed on `peptide`.

| Column | Description |
|---|---|
| `peptide` | candidate peptide sequence (upper case) |
| `peptide_length` | length (aa) |
| `match_kind` | `exact` / `substr` / `no_ms` |
| `n_groups_hit` | number of analysis groups hit (0-3) |
| `groups_hit` | names of the groups hit, comma-separated |
| `total_psm` | total number of PSM hits |
| `best_qvalue` / `best_probability` | best value across groups |
| `psm_sequences` | the PSM sequences actually measured (longer than the candidate for substring evidence) |
| `provenance` | `canonical_only` / `ncorf_only` / `shared` / `na` |
| `genes` | genes mapped to |
| `lowcomplex` | low-complexity reason (e.g. `homopolymer_run=9`), normally empty |
| `n_psm_shared` | number of PSM sequences in its evidence also claimed by **other candidates** |
| `unique_evidence` | whether it exclusively owns at least one PSM (`true` / `false`; empty when there is no evidence) |
| `candidate_tap` / `candidate_hla_types` | original annotations from the candidate table |
| `candidate_n_orf` / `candidate_n_rows` | number of ORFs mapped / number of rows in the original table |
| `<GROUP>_psm` / `_best_q` / `_best_prob` | per-group detail |

### hits.tsv

Per-PSM hit detail; rows with `is_candidate=false` appear only under `--keep-all-hits`.
It contains a `lowcomplex` column marking whether that PSM sequence is a low-complexity peptide.

### summary.json

`funnel` (funnel counts), `groups` (per-group statistics), `caveats` (interpretation warnings),
`lowcomplex_rules` (filter thresholds), `drop_lowcomplex` (whether dropping is enabled).

The two deduplication metrics inside `funnel`:

- `hit_unique_evidence`: number of candidates with exclusive evidence. **Use this to count
  independent hits**; do not use `hit_any_group` directly.
- `psm_sequences_shared_by_multiple_candidates`: number of PSM sequences shared by several candidates.

### provenance.json

Input file sizes plus md5 of the first and last 1 MB, so that input drift can be re-checked.

---

## Decision criteria

| Rule | Value | Rationale |
|---|---|---|
| PSM-level FDR | <= 1% | FragPipe already applies group FDR per PE group |
| Length | 8-11 aa | matches the candidate table and the workflow `digest_min/max_length` |
| Is Decoy | excluded | — |
| Modifications | excluded by default, counted separately | a modified PSM is not the same as the bare peptide epitope |
| Match mode | exact + substring | a non-specific search leaves extra residues at either end |
| Low complexity | homopolymer run >= 4 or single-residue fraction >= 40% | poly-L and the like are accepted false-positive sequences; annotated only by default, removed only under `--drop-lowcomplex` |

### Why substring matching is allowed

The workflow uses `search_enzyme_name_1=nonspecific` and `num_enzyme_termini=0`, so PSMs are
often longer than the true epitope. All 3 pieces of evidence observed were **substring matches**,
which pure exact matching would miss:

| Candidate peptide | PSM measured | Provenance |
|---|---|---|
| `VTEGSFVYK` | `KVTEGSFVYK` | GDI2 (canonical protein) |
| `MLEENTNILK` | `KMLEENTNILK` | TMOD3 (canonical protein) |
| `YLAEKYLQK` | `KYLAEKYLQKL` | ncORF |

Use `--no-substr` to fall back to exact matching only.

### Substring matching necessarily causes double counting

A single PSM is often claimed by **several** candidates. Observed case: the PSM sequence
`FRWTDGSTL` matches both the candidate `FRWTDGSTL` (exact) and `RWTDGSTL` (substr, a substring
fragment of the former). Summing per candidate would count one piece of evidence twice and
systematically inflate the number of hits.

Implementation of deduplication: first build an index from PSM sequence -> set of candidates
that claim it, then label each candidate with:

- `n_psm_shared`: how many of its evidence PSMs are also claimed by other candidates
- `unique_evidence`: whether it exclusively owns at least one PSM

Only exclusive ownership counts as independent evidence. Use `funnel.hit_unique_evidence`
to count independent hits.

### Low-complexity filtering

Among the 30,015 PSMs of PXD079646 there are 3 poly-leucine peptides (`LLLLLLLLL`,
`LLLLLLLLLL` x2). All three are genuine search output (confirmed by re-reading column 3 of the
original `psm.tsv`), but poly-L is an accepted low-complexity false-positive sequence and cannot
serve as evidence that "some candidate peptide was identified".

Decided by `low_complexity_reason()`, matching either rule:

| Rule | Threshold | Cases caught |
|---|---|---|
| Homopolymer run | >= 4 | `LLLLLLLLL`(9), `LLLLLLLLLL`(10) |
| Single-residue fraction | >= 40% | no additional hit in this dataset |

**By default these are annotated but not removed** (recorded in the `lowcomplex` column);
`--drop-lowcomplex` removes them from the evidence, so both conventions stay reproducible.
The per-group statistics additionally provide `psm_hit_lowcomplex` / `lowcomplex_reasons`.

### Provenance assignment

Build a `Protein ID -> PE` mapping from the FASTA, then see which group the protein a PSM maps
to belongs to:

- `PE=1` -> `canonical_only` (encoded by a canonical protein)
- `PE=2` -> `ncorf_only` (ncORF, i.e. `lcl|NCORF_xxx`)
- both -> `shared` (cannot be attributed to one alone)

Protein IDs are not uniformly formatted, so they must be parsed piece by piece: `Q09666` /
`P55061-2` (isoform) / `lcl|NCORF_xxx|NCORF_HUMAN predicted_orf PE=2`.

---

## Usage

From the `docker/` directory (the wrapper resolves its sibling paths from there):

```bash
./scripts/stage4_ms.sh                              # all three groups by default
./scripts/stage4_ms.sh -g Velos_TS1912_2022_2       # run a single group
./scripts/stage4_ms.sh -c other_candidates.tsv      # use a different candidate table
./scripts/stage4_ms.sh --no-substr                  # exact matching only
./scripts/stage4_ms.sh --allow-modified             # allow modified PSMs
./scripts/stage4_ms.sh --drop-lowcomplex            # drop low-complexity peptides
./scripts/stage4_ms.sh -c cand.tsv --out /tmp/x     # explicit output directory
./scripts/stage4_ms.sh -h                           # help
```

> **Long options must be forwarded together with their value.** The values of `--cand FILE` /
> `--out DIR` / `--groups A,B` are passed to Python along with the option; valueless switches
> (`--no-substr` / `--allow-modified` / `--keep-all-hits` / `--drop-lowcomplex`) are listed in
> `NOARG` in the wrapper. **Every new valueless switch must be added to `NOARG`**, otherwise it
> will swallow the following argument.

> **Always pass `--out` when verifying.** Without `--out` the script writes to the default
> directory `work/result/stage4_ms/` and overwrites the archived production results.

> Do **not** use `run_stage.sh stage4` on the host: it first calls `setup_links.sh`, which by
default wants to create `/work` and `/refs`. Those are container paths and are not writable on
> the host. Call `docker/scripts/stage4_ms.sh` directly instead.

---

## Current results (2026-12-01, PXD079646)

Both candidate tables were run and point the same way: **very few hits, and even fewer with
independent evidence.**

### A. The authors' 67-peptide table (`data/ms_PXD079646/candidates/HLA_TAP.txt`)

Output in `work/result/stage4_ms/`, default conventions.

```
unique candidate peptides      67
with MS evidence                 3   (exact 0 / substring only 3)
independent evidence             3   (0 PSMs shared between candidates)
without MS evidence             64
provenance distribution         canonical_only 2 / ncorf_only 1
```

None of the 3 hits has a low-complexity issue:

| Candidate peptide | PSM measured | Provenance | Protein |
|---|---|---|---|
| `VTEGSFVYK` | `KVTEGSFVYK` | `canonical_only` | GDI2 |
| `MLEENTNILK` | `KMLEENTNILK` | `canonical_only` | TMOD3 |
| `YLAEKYLQK` | `KYLAEKYLQKL` | `ncorf_only` | ncORF |

### B. Our own circRNA candidates (stage2c output, `work/tmp_input/circ_cand_stage4.tsv`)

Output in `work/result/stage4_ms_circ/`, using `--drop-lowcomplex`.

| Convention | With evidence | exact | Independent evidence | Shared PSMs |
|---|---|---|---|---|
| Annotate only (default) | 6 | 3 | **1** | 3 |
| `--drop-lowcomplex` | 3 | 1 | **1** | 1 |

The 3 dropped entries are all poly-leucine (`LLLLLLLL` / `LLLLLLLLL` / `LLLLLLLLLL`, all from
`exploris_TS1809_2023_1`). The remaining 3:

| Candidate peptide | Match | Provenance | Protein | Independent |
|---|---|---|---|---|
| `EREVELLK` | substr | `canonical_only` | TTN (Titin) | **yes** |
| `FRWTDGSTL` | exact | `ncorf_only` | ncORF | no (shares a PSM with the next row) |
| `RWTDGSTL` | substr | `ncorf_only` | ncORF | no |

**Both conventions give 1 piece of independent evidence** (`EREVELLK`, a canonical protein),
so the low-complexity filter does not change the direction of the conclusion; it only brings
`hit_any_group` back from an inflated 6 to the true 3.

Candidate conversion rate: 34,551 -> 3 (0.0087%), with 1 independent.
`FRWTDGSTL` is the only exact hit of ncORF origin, but with a single PSM from a single group and
a single donor it is **not enough to support a positive conclusion**.

PSM counts per group (identical for both tables): Exploris_TS1912_2023_2 17,807, all passing 1% FDR;
Exploris_TS1809_2023_1 11,650; Velos_TS1912_2022_2 556.

### The candidate table and the data do not come from the same source

The authors' 67-peptide table (section A above) and our own 34,551 peptides (section B
above) both lead to the same
conclusion: **the candidate table and PXD079646 are not the same set of samples**, so the hit
rate says nothing about the quality of the candidate table itself. Genuinely testing our 1,033
DeepTAP-positive peptides would require HLA-I immunopeptidome data from **matched samples**.

**Interpretation caveats that must appear in the conclusions:**

1. **The candidate table and the dataset are not matched.** The candidates derive from the
   GSE89408 transcriptome (circRNA / ncORF), whereas PXD079646 is third-party HLA ligand data
   from RA synovial tissue. Zero hits do not mean the candidate peptides are not real, only that
   they were **not observed in this dataset**.
2. **Hits rest mainly on substring evidence**, i.e. the measured PSM is longer than the
   candidate peptide, which is not the same as that epitope being independently identified.
3. **Hits to canonical proteins** (GDI2, TMOD3, TTN) show that these "circRNA-encoded
   peptides" share sequence with host proteins and cannot be attributed to a circRNA origin on
   MS evidence alone - the common attribution difficulty of all IRES/circRNA translation work.
4. **Group FDR is not subset FDR.** The ncORF group (PE=2, 28,656 entries) has a small sample
   size, so its 1% FDR does not hold globally.
5. **The two instruments are not directly comparable.** Exploris uses a 20 ppm fragment
   tolerance, Velos 0.6 Da.
6. `filter.log` records only TS1912 (17,807 PSMs), while `TS1809_2023_1` contributes another
   11,650 PSMs with no FDR provenance record; "9 RAW" is actually 6 Exploris + 3 Velos runs
   from **2 donors** (TS1809 / TS1912), not 9 replicates.
7. **Count independent hits with `funnel.hit_unique_evidence`**, not `hit_any_group`; the
   latter is inflated because one PSM is claimed by several candidates.