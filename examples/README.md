# Examples

Two self-contained examples, each runnable on its own against the
`ncpeak/base` image. They differ in which upstream branch they start from
and which part of the pipeline they exercise.

| Directory | Branch | Highlights | Full run time |
| --- | --- | --- | --- |
| [`minimal_lncrna`](minimal_lncrna/) | lncRNA | 9,863 significant genes → 100 stratified samples → 78,368 peptides | 9 min 14 s (16 cores) |
| [`minimal_pseudogene`](minimal_pseudogene/) | pseudogene | 3,023 significant genes → 100 stratified samples → 224,743 peptides | 23 min 28 s (16 cores) |

## How to choose

The two examples are a matched pair: their scripts, parameters and criteria
are identical and only the upstream gene type differs, which makes them useful
for comparing branches: the same command over lncRNAs and over pseudogenes
yields coding rates of 7.2% and 37.0%. Read either one to follow the
non-coding branch end to end, and diff the two to see what the gene type
alone changes.

## Common shape

Both start from a frozen differential-expression result and stop at
NetMHCpan binding prediction:

```
stage1   quantification                  ┐
stage1b  DESeq2 differential expression  ┼─ already done, frozen into data/

         ↓  ← each example starts here

stage2   ORFfinder                       ┐
stage2b  CPAT ∩ CPC2 coding filter       │  runs for real
         cut 8-11mer candidate peptides  │
         NetMHCpan-4.1 (EL_Rank < 2)     ┘  ← each example ends here

stage3   HLA typing                      ✗ not covered
stage4   mass-spectrometry validation    ✗ not covered
stage5   NetChop → DeepTAP → TABR-BERT   ✗ not covered
```

The upstream steps are standard operations already implemented in full on the
complete dataset (`docker/scripts/stage1b_*.sh`), so the examples spend their
size budget where the information is rather than shipping terabytes of BAMs.

## Running

Each example has a `scripts/run_*.sh` entry point:

```bash
cd minimal_lncrna
./scripts/run_lncrna.sh --check        # run and compare against expected/
```

Common flags: `--skip-netmhcpan` (stop before binding prediction) and
`--check` (compare against `expected/`). `PEP_LIMIT=N` caps the peptide count
for a quick smoke test; it is off by default, because truncating peptides
falsifies the ratios between steps. Narrowing the **input gene set** instead is
the supported way to make an example smaller.

## External dependencies

Two things are not committed:

| Dependency | Path |
| --- | --- |
| GRCh38 genome (806 MB) | `refs/data/genome/GRCh38.primary_assembly.genome.fa.gz` |
| NetMHCpan-4.1 | `refs/tools-restricted/netMHCpan-4.1/` |

NetMHCpan is **licence-restricted**: obtain it from DTU yourself and never
commit it. Without it, add `--skip-netmhcpan`; every step before binding
prediction still runs and the script exits 0.

Both paths are overridable per run: set `DATA_DIR` for the reference data and
`RESTRICTED_DIR` for the restricted software, or `REF_DIR` to relocate both.