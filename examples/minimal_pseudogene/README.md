# Minimal reproducible example: significant pseudogenes → non-canonical ORF → HLA-I binding peptides

This is the **pseudogene counterpart** of [`../minimal_lncrna`](../minimal_lncrna): the
input shape, the downstream script and every criterion are identical, and only the
**upstream gene type** differs — lncRNAs there, pseudogenes here.

Measured (16 cores): **23 min 28 s** for the full run including NetMHCpan, and about
**30 s** for the six steps before binding prediction.

## Where this sits in the pipeline

```
stage1   pseudogene quantification (featureCounts)  ┐
         15,204 genes × 176 samples                  │
         (the DE group file uses 174 of them)        │
stage1b  DESeq2 differential expression (author's)   ┼─ already done, frozen into data/
         3,023 significant (Up 2,306 / Down 717)     │
stage1c  circRNA four-tool merge                     ┘  ← different data source, not used

         ↓  ← start here: 100 significant pseudogenes (Up 50 + Down 50)

stage2   transcript sequences + ORFfinder            ┐
         100 transcripts → 1,616 ORFs                 │
stage2b  coding filter (CPAT ∩ CPC2)                 │ same script as the lncRNA branch,
         37 transcripts / 1,071 ORFs                 │ only data/ is swapped
         8–11mer candidate peptides                   │
         224,743 unique peptides                      │
         NetMHCpan-4.1 (EL_Rank < 2)                 ┘  ← end here

stage3   HLA typing                                  ✗ not covered
stage4   mass-spectrometry validation                ✗ not covered
stage5   NetChop→DeepTAP→TABR                        ✗ not covered
```

The diagram has **exactly the same structure** as the one in
[`../minimal_lncrna`](../minimal_lncrna): stage1b is frozen into `data/`, the run starts
at stage2 and ends at NetMHCpan. Only the branch label and the numbers differ:

| | minimal_lncrna | minimal_pseudogene |
|---|---|---|
| Upstream branch | lncRNA | **pseudogene** |
| Significant genes (full) | 9,863 (Up 6,051 / Down 3,812) | **3,023** (Up 2,306 / Down 717) |
| Taken by this example | 100 (Up 50 + Down 50) | **100 (Up 50 + Down 50)** |
| Transcripts → ORFs | 685 → 9,723 | **100 → 1,616** |
| Coding | 49 transcripts / 1,204 ORFs | **37 transcripts / 1,071 ORFs** |
| Candidate peptides | 78,368 | **224,743** |
| Binding pairs / unique binders | 14,135 / 10,553 | **37,430 / 28,250** |
| Full run time | 9 min 14 s | **23 min 28 s** |

## Why only 100 pseudogenes

The full set of 3,023 significant pseudogenes would produce **2,599,440 peptides**, and
NetMHCpan would need **about 2.2 hours** — far too slow for a "minimal example" that
anyone can reproduce on a whim. So, exactly as in the lncRNA example, the example
**narrows the input gene count** to 100, which drops it to 224,743 peptides and 23
minutes.

The property that matters: **only input genes are narrowed; `PEP_LIMIT` is never used to
truncate peptides.** The 100 selected genes run the complete chain, so the ratio between
any two steps is real, and the baseline in `expected/` is a genuine full-peptide result.

## Sampling: do not take the top 100 by padj

Intuitively "the 100 most significant" looks most representative, but measurement says
it is badly skewed:

| Selection | Up | Down |
| --- | --- | --- |
| All 3,023 | 2,306 | 717 |
| Top 100 by padj | **21** | **79** |

The Down direction carries stronger signal, so truncating on padj filters out a large
share of the Up genes. This example therefore samples **stratified**: the 50
smallest-padj genes from each direction, giving `data/` a 50/50 Up/Down split.

The 100 selected genes span padj from 2.13e-133 down to 1.99e-20, and |log2FC| from 1.09
to 24.94.

## The pseudogene branch once yielded zero

This example also records a real result. Running the same chain on **5 samples**:

| | 5 samples | 174 samples |
|---|---|---|
| Pass the expression filter | 1,501 | 10,622 |
| Significant (padj<0.05 and \|log2FC\|>1) | **0** | **3,023** (Up 2,306 / Down 717) |
| Smallest padj | 0.265 | **2.13e-133** |

Same command, same GTF, same criteria — only the sample count changed, and the
conclusion went from "no differentially expressed pseudogenes" to "3,023 significant".
The variable that actually mattered was **sample size**, not the code or the parameters.

## Layout

```
data/
  pseudogene_DE.tsv         100 rows of DESeq2 output (RA vs HC, subset of the full 174-sample run)
  pseudogene_sig_genes.txt  100 significant gene IDs (Up 50 + Down 50)
  pseudogene_sig.gtf        subset GTF for those genes (100 transcripts)
scripts/
  run_pseudogene.sh         one-shot runner
expected/
  bound_peptides.tsv        37,430 binding pairs, directly diffable
  SHA256SUMS                hashes for input.fasta / peptides.txt (the large files stay out of the repo)
  summary.txt               per-step counts, directly diffable
```

## Why start from the DESeq2 result

Same reasoning as `../minimal_lncrna`: BAM → featureCounts → DESeq2 are standard
operations, implemented in `docker/scripts/stage1b_pseudogene.sh`. This machine has no
BAMs for the 174 samples (174 × FASTQ ≈ 2.7 TB, more than the disk holds), but the
author's full count matrix is at hand, so `data/pseudogene_DE.tsv` is a subset **carved
out of the real full-scale result** — not resampled, not fabricated.

## Usage

```bash
./scripts/run_pseudogene.sh                     # full run (~23 min including NetMHCpan)
./scripts/run_pseudogene.sh --skip-netmhcpan    # skip binding prediction (~30 s)
./scripts/run_pseudogene.sh --check             # byte-for-byte comparison against expected/
PEP_LIMIT=50000 ./scripts/run_pseudogene.sh     # cap the peptide count for a quick smoke test
```

## External dependencies

| Dependency | Path | Notes |
| --- | --- | --- |
| GRCh38 genome | `refs/data/genome/GRCh38.primary_assembly.genome.fa.gz` | 806 MB, not committed |
| NetMHCpan-4.1 | `refs/tools-restricted/netMHCpan-4.1/` | **licence-restricted: obtain it yourself, never commit it** |

Without NetMHCpan, add `--skip-netmhcpan`: the first six steps still run to completion
and the script exits 0.

## About the NetMHCpan cost

NetMHCpan is **single-threaded** (one process saturates one core), and 225k peptides have
to run against 7 alleles. The alleles are independent, so the script parallelises across
them (`JOBS`, default `nproc`):

| Strategy | Wall time | Cores used |
|---|---|---|
| Serial | ≈ 2.7 h | 1 / 16 |
| **Parallel (current)** | **≈ 23 min** | 7 / 16 |

`PEP_LIMIT` defaults to **0, meaning no limit**, matching the main pipeline. Setting it to
`N` keeps only the first N peptides in lexicographic order, for smoke-testing the chain.
With `PEP_LIMIT` set, `peptides` / `bound_pairs` will differ from
`expected/summary.txt`; a `--check` mismatch is then expected.

## Relationship to the lncRNA branch

Both branches share `docker/scripts/stage2b_orf_noncoding.sh`; the branch name
`pseudogene` / `lncRNA` only decides which gene list is read. Anything that works in
this example therefore applies to the lncRNA side too — just swap the three files in
`data/` for those in [`../minimal_lncrna`](../minimal_lncrna).