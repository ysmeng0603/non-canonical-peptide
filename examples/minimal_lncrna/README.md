# Minimal reproducible example: significant lncRNA → non-canonical ORF → HLA-I binding peptides

This is the **lncRNA counterpart** of [`../minimal_pseudogene`](../minimal_pseudogene): the
input shape, the downstream script and every criterion are identical, and only the
**upstream gene type** differs. On the lncRNA side **9,863** significant genes come from
174 samples (Up 6,051 / Down 3,812), of which this example takes 100 by stratified
sampling (Up 50 + Down 50).

Measured (16 cores): the six non-NetMHCpan steps process 685 transcripts in **22 s**.

## Where this sits in the pipeline

```
stage1   lncRNA quantification (featureCounts)  ┐
         37,574 genes × 176 samples              │
stage1b  DESeq2 differential expression (gene)   ┼─ already done, frozen into data/
         34,185 pass the expression filter       │
         9,863 significant (Up 6,051/Down 3,812) │
stage1c  circRNA four-tool merge                 ┘  ← different data source, not used

         ↓  ← start here: 100 significant lncRNAs (Up 50 + Down 50)

stage2   transcript sequences + ORFfinder        ┐
         685 transcripts → 9,723 ORFs             │
stage2b  coding filter (CPAT ∩ CPC2)              │ same script as the pseudogene branch,
         49 transcripts / 1,204 ORFs              │ only data/ is swapped
                                                   │ coding rate 7.2% (pseudogene 37.0%)
         8–11mer candidate peptides                │
         78,368 unique peptides                    │
         NetMHCpan-4.1 (EL_Rank < 2)              ┘  ← end here

stage3   HLA typing                               ✗ not covered
stage4   mass-spectrometry validation             ✗ not covered
stage5   NetChop→DeepTAP→TABR                     ✗ not covered
```

## Why 100 genes rather than all 9,863

Could the full set run? Technically yes; the cost sits in NetMHCpan:

| Scale | Transcripts | Coding transcripts | Unique peptides | NetMHCpan wall time |
|---|---|---|---|---|
| 9,863 genes (all) | 58,283 | 4,348 | 5,185,827 | ≈ 1.5 h (parallel) |
| 100 genes (this example) | 685 | 49 | 78,368 | **9 min 14 s** (7 alleles in parallel) |

5,185,827 peptides blow far past a "minimal example" budget (still 1.5 h after
parallelisation, and a 5.2M-line peptide list cannot ship with the example). So the
example takes 100 significant genes (see the next section for the sampling rule) and
lets the upstream run **at full scale**, from sequences through ORFs and the coding
filter to peptide cutting. Only the gene count is narrowed. Peptides are never
truncated, so the ratio between every pair of steps stays real.

## NetMHCpan is single-threaded, but alleles run in parallel

NetMHCpan itself is single-threaded — measured `%CPU=99.9`, `NLWP=1`: one process
saturates one core while the other 15 idle. Seven alleles have to be run, and the
early script looped over them serially, paying that single-core cost seven times:

| Strategy | Wall time | CPU utilisation |
|---|---|---|
| Serial (allele by allele) | ≈ 50 min | 1 / 16 cores |
| **Parallel (across alleles)** | **9 min 14 s** | 7 / 16 cores |

Alleles share no state — each writes its own output file — so plain background
concurrency is safe. The script throttles with `JOBS`; on a busy machine use
`JOBS=4 ./scripts/run_lncrna.sh`.

**Parallelism does not change the result**: for a given allele, serial and parallel
runs are byte-identical (`sha256` matches). The only difference is the temporary
directory name NetMHCpan writes on its own line 4 (a random string).
`bound_peptides.tsv` keeps only peptide, allele and value — no paths — so it
reproduces stably.

## A sampling bias worth spelling out

**Do not simply take the top 100 by padj.** Intuitively "the 100 most significant"
looks most representative, but measurement says it is badly skewed:

| Selection | Up | Down |
| --- | --- | --- |
| All 9,863 | 6,051 | 3,812 |
| Top 100 by padj | **3** | **97** |

The Down direction carries stronger signal: the strongest Down gene reaches padj
**8.5e-92**, while the most significant Up gene only ranks 16th at padj 4.0e-65.
Truncating on padj therefore filters out almost every Up gene.

So this example samples **stratified**: the 50 smallest-padj genes from each direction.
`data/` thus holds a 50/50 Up/Down split, giving both directions equal representation
instead of suggesting that lncRNA differential expression is almost entirely
down-regulation.

The trap is worth recording: **sorting by a single statistic and taking the top N
silently rewrites the composition of your sample.**

## Layout

```
data/
  lncRNA_DE.tsv         100 rows of DESeq2 output (RA vs HC, 174 samples)
  lncRNA_sig_genes.txt  100 significant gene IDs (Up 50 + Down 50)
  lncRNA_sig.gtf        subset GTF for those genes (685 transcripts, 1.0 MB)
scripts/
  run_lncrna.sh         one-shot runner
expected/
  summary.txt           per-step counts, directly diffable
  bound_peptides.tsv    binding pairs (peptide + allele), directly diffable
  SHA256SUMS            hash baseline for input.fasta / peptides.txt
```

## Comparison with minimal_pseudogene

Both examples have the same shape; scale and coding rate differ:

| | minimal_lncrna | **minimal_pseudogene** |
| --- | --- | --- |
| Upstream branch | lncRNA (174 samples) | **pseudogene (174 samples)** |
| Significant genes (full) | 9,863 (Up 6,051 / Down 3,812) | **3,023** (Up 2,306 / Down 717) |
| Taken by this example | 100 (Up50/Down50) | **100** (Up50/Down50) |
| Transcripts → ORFs | 685 → 9,723 | **100 → 1,616** |
| Coding transcripts | 49 (7.2%) | **37 (37.0%)** |
| Unique peptides | 78,368 | **224,743** |
| Full run time | 9 min 14 s | **23 min 28 s** |

The 7.2% coding rate is well below the pseudogene's 37.0%. That is not a bug: lncRNAs
are a non-coding transcript pool to begin with, so CPAT/CPC2 naturally call a smaller
fraction coding. Pseudogene sets contain many processed pseudogenes that "look
coding", so a higher rate there is expected.

## Usage

```bash
./scripts/run_lncrna.sh                     # full run (~22 s without NetMHCpan)
./scripts/run_lncrna.sh --skip-netmhcpan    # skip binding prediction
PEP_LIMIT=5000 ./scripts/run_lncrna.sh      # cap the peptide count for a quick smoke test
./scripts/run_lncrna.sh --check             # compare against expected/
```

## External dependencies

| Dependency | Path | Notes |
| --- | --- | --- |
| GRCh38 genome | `refs/data/genome/GRCh38.primary_assembly.genome.fa.gz` | 806 MB, not committed |
| NetMHCpan-4.1 | `refs/tools-restricted/netMHCpan-4.1/` | **licence-restricted: obtain it yourself, never commit it** |

Without NetMHCpan, add `--skip-netmhcpan`: the first six steps still run to completion
and the script exits 0.

## How the upstream was produced

The three files in `data/` come from the author's full count matrix, the same batch
and the same day as [`../minimal_pseudogene`](../minimal_pseudogene):

```bash
docker run --rm -u "$(id -u):$(id -g)" -v $PWD:/w -v .../scripts:/s:ro -w /w \
  -e FC_FILE=/in/lncRNA_gene_featureCounts.txt \
  -e GRP_FILE=/w/sample_groups.tsv \
  ncpeak/r:0.8 /opt/conda/envs/r41/bin/Rscript /s/lncrna_deseq2.R
```

Result: 37,574 genes → 34,185 pass the filter → 9,863 significant (padj<0.05 and
|log2FC|>1).

> **Do not compare this directly with the paper's 7,848.** The paper totals three
> contrasts (HC-eRA / HC-estRA / estRA-eRA); the local grouping table only has a
> two-way HC/RA split, and the paper counts `significance != "Stable"`, a different
> criterion from `padj<0.05 & |log2FC|>1` used here. This is an independent count,
> not a reproduction.