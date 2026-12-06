# docker

Container packaging for the non-canonical HLA-I peptide pipeline, plus the driver
scripts used to run it end to end.

The pipeline needs a heterogeneous toolchain (STAR, rMATS, JCAST, CPAT, CPC2,
ORFfinder, the four circRNA callers, NetMHCpan, NetChop, DeepTAP, TRUST4/TABR-BERT,
a py27 environment for some of them and R/Bioconductor for DESeq2). The images pin
all of it to exact versions so that results do not drift with the host.

Two layers are involved:

- **Outer layer** — `docker/scripts/*.sh` run on the host and start a container with
  `docker run`, bind-mounting the reference data, the raw reads and the work
  directory. This is what the numbered stages are driven from.
- **Inner layer** — tools and conda environments installed inside the image. The
  stages never install anything at run time.

## Images

| Image | Contents | Used by |
|---|---|---|
| `ncpeak/base:0.8` | Miniforge, py27 / py3 / R 4.1 environments, JCAST, CPAT, CPC2, ORFfinder, IRESfinder, circRNA_finder, find_circ, CIRI2, CIRCexplorer2, torch 2.1.2 (CPU) | `stage2`, `stage2b`, `stage2c`, `stage5` |
| `ncpeak/r:0.3` | `ncpeak/base` 0.7 plus a desktop build toolchain and Bioconductor 3.14 (DESeq2 1.34.0); adds no new tools, so the drivers in `stage1`-`stage3` could equally run on the base image | `stage1`, `stage1b`, `stage3` |

`ncpeak/base:0.6` and `0.7` also exist but are superseded by 0.8. `Dockerfile.r` and
`build-r.sh` still default to `BASE_TAG=0.3`, which predates 0.7; the shipped
`ncpeak/r:0.3` image was in fact built on top of 0.7. Pass `BASE_TAG=0.8` when
rebuilding it on the current base.

Restricted software is **not** baked into any image and is never redistributed:

- NetMHCpan-4.1 and NetChop-3.1 must be obtained from DTU Health Tech under their
  own licence. They are bind-mounted read-only into `stage3` / `stage5` only.
- `compose.yaml` mounts them at `/opt/software/netMHCpan-4.1` and
  `/opt/software/netchop-3.1`.

### The images cannot be rebuilt from this repository

`Dockerfile.base` COPYs several third-party archives that are deliberately not
tracked here (`refs/tools/cpat-3.0.5.zip`, `CIRI_v2.0.6.zip`, `find_circ-v1.2.zip`,
`circRNA_finder/`, `IRESfinder/`, the torch wheel, JCAST `v0.3.5.tar.gz`,
`ORFfinder/`, `CPC2`). The build is reproducible only on a machine that has them.
In practice, **pull or load a prebuilt image** and do not expect `docker build` to
work from a fresh clone.

```bash
# pull, if a registry is available
docker pull <registry>/ncpeak/base:0.8

# otherwise ship the image as a tarball
docker save ncpeak/base:0.8 | gzip > ncpeak-base-0.8.tar.gz
gunzip -c ncpeak-base-0.8.tar.gz | docker load

# sanity check (python2 lives in the py27 conda env, not on the default PATH)
docker run --rm ncpeak/base:0.8 bash -c 'which ORFfinder cpat_run CPC2.py; ls /opt/conda/envs/py27/bin/python2'
```

### Rebuilding: point the build at your copies

Everything that is not in the repository lives under `refs/`, split by how the
pipeline gets at it. The three directories are not interchangeable:

| Directory | Holds | Reaches the pipeline by |
|---|---|---|
| `refs/tools/` | third-party archives built into the image (`cpat`, `CIRI2`, `CPC2`, ...) | copied at build time |
| `refs/tools-restricted/` | software that cannot be redistributed (`NetMHCpan`, `NetChop`, `DeepTAP`, `TABR-BERT`, `arcasHLA`) | mounted read-only at run time |
| `refs/data/` | reference data (`genome`, `annotation`, `circ_index`, `trust4`, ...) | mounted read-only at run time |

Only `refs/tools/` is a build arg, so only it must stay inside the build context
(`docker/`). Both run-time directories can live anywhere on the host, since they are
never copied.

| Variable | Default | Points at |
|---|---|---|
| `TOOLS_DIR` | `refs/tools` | build-time archives (build arg) |
| `DATA_DIR` | `refs/data` | reference data |
| `RESTRICTED_DIR` | `refs/tools-restricted` | licence-restricted software |
| `REF_DIR` | `refs` | root of the tree; the two run-time directories default to their subdirectories under it |

`refs/tools/` must be a real directory: buildx does not follow symlinks inside the
context, so a symlinked `refs/tools` fails every COPY with `not found`. Use `cp -al`
to link the files in without copying the gigabytes (`cp -al` leaves files owned by
another user unlinked, since the kernel forbids it; copy those individually).

All the archive paths below are derived from `TOOLS_DIR`, so moving the whole
tool directory needs one argument rather than nine:

```bash
cd docker
TOOLS_DIR=vendor/models ./buildx-build.sh -t ncpeak/base:0.8
BASE_TAG=0.8 ./build-r.sh -t ncpeak/r:0.8             # builds on ncpeak/base:0.8
```

Point an individual archive somewhere else only when just that one is separate;
it overrides the `TOOLS_DIR` default for that file.

| Build arg | Default | Expects |
|---|---|---|
| `TOOLS_DIR` | `refs/tools` | root for every archive below |
| `BASE_IMAGE` | `docker.m.daocloud.io/library/ubuntu:24.04` | base OS image |
| `JCAST_TARBALL` | `${TOOLS_DIR}/v0.3.5.tar.gz` | JCAST source tarball |
| `CPAT_ZIP` | `${TOOLS_DIR}/cpat-3.0.5.zip` | CPAT 3.0.5 zip |
| `IRESFINDER_DIR` | `${TOOLS_DIR}/IRESfinder` | IRESfinder source directory |
| `FIND_CIRC_ZIP` | `${TOOLS_DIR}/find_circ-v1.2.zip` | find_circ 1.2 zip |
| `CIRI2_ZIP` | `${TOOLS_DIR}/CIRI_v2.0.6.zip` | CIRI2 2.0.6 zip |
| `CIRCRNA_FINDER_DIR` | `${TOOLS_DIR}/circRNA_finder` | circRNA_finder source directory |
| `TORCH_WHEEL` | `${TOOLS_DIR}/pytorch/torch-2.1.2+cpu-cp310-cp310-linux_x86_64.whl` | torch CPU wheel |
| `ORFFINDER_LOCAL` | `${TOOLS_DIR}/ORFfinder/ORFfinder.gz` | ORFfinder binary (gz) |
| `ORFFINDER_URL` | NCBI FTP | fallback download when the local file is absent |
| `CPC2_LOCAL` | `${TOOLS_DIR}/CPC2` | CPC2 package directory |
| `MINIFORGE_MIRROR`, `MINIFORGE_URL` | Tsinghua / GitHub | Miniforge installer |

`build-r.sh` builds the R layer. It starts a local registry on `127.0.0.1:5000`,
pushes `ncpeak/base` to it and then builds `Dockerfile.r`, because buildkit would
otherwise resolve the unpinned base name against the unreachable Docker Hub.

`buildx-build.sh` defaults the Dockerfile to `Dockerfile.base` and the build
context to `docker/`, so `docker/` must be the context for the default arg paths
to resolve. Calling `docker buildx build` directly works too, but then pass
`-f docker/Dockerfile.base docker` (or `cd docker` first); with the repository
root as context every default path fails to resolve.

A path must be reachable from the context: Docker refuses to copy from outside
it, and `.dockerignore` deliberately excludes the large reference directories
(`refs/genome/`, `refs/circ_index/`, `refs/star_index/`, ...). Symlinks inside
the context are not followed either, so a `refs` that points elsewhere must be a
real directory. Place the archives under `docker/` instead. A wrong path fails
the build with `"/<path>": not found`.

The defaults assume the files are where `download_models.sh` and prior manual
setup left them. On a fresh clone this section does not apply: the archives are
not tracked, so pull or load a prebuilt image instead (see above).

All of them except `BASE_IMAGE`, `MINIFORGE_*` and `ORFFINDER_URL` are copied in
without a fallback: the build fails with `"/refs/tools/...": not found` for any
that are missing. `ORFFINDER_LOCAL` is the one exception, because the ORFfinder
step downloads it from NCBI when the copied file is empty. Providing only `CPAT_ZIP`
and `CPC2_LOCAL` is not enough — `JCAST_TARBALL`, `IRESFINDER_DIR`,
`FIND_CIRC_ZIP`, `CIRI2_ZIP`, `CIRCRNA_FINDER_DIR`, `TORCH_WHEEL` and
`ORFFINDER_LOCAL` are needed as well.

## Directory layout

| Path | Purpose |
|---|---|
| `Dockerfile.base` | Base image: toolchain, conda environments, third-party callers |
| `Dockerfile.r` | R image layered on the base image |
| `envs/` | Conda environment specifications consumed by `Dockerfile.base` |
| `compose.yaml` | Service definitions (`shell`, `stage1`-`stage5`, `verify`) |
| `scripts/` | Driver scripts; `run_stage.sh` is the unified entry point |
| `verify/` | Input checks, paper-anchor assertions, `stage4_ms` I/O contract |
| `buildx-build.sh`, `buildx-builder.toml` | Build helper for the above images |
| `download_models.sh` | Fetches the TABR-BERT model weights (not vendored here) |

## Tools

`refs/tools/` holds only the packages that must be copied into the image because
they are not on any package index. Everything else comes from conda or pip and needs
no directory at all. Versions were read back from `ncpeak/base:0.8`.

### Copied from `refs/tools/` (build time)

Nine entries, each named by an ARG in `Dockerfile.base`.

| Entry | Tool | Version | Role |
|---|---|---|---|
| `v0.3.5.tar.gz` | JCAST | 0.3.5 | Junction-centric transcript translation |
| `cpat-3.0.5.zip` | CPAT | 3.0.5 | Coding-potential filter, cutoff 0.364 |
| `IRESfinder/` | IRESfinder | snapshot | IRES motif scan |
| `find_circ-v1.2.zip` | find_circ | 1.2 | circRNA caller |
| `CIRI_v2.0.6.zip` | CIRI2 | 2.0.6 | circRNA caller; the only 1-based one |
| `circRNA_finder/` | circRNA_finder | 2015-11-10 snapshot | circRNA caller; BSJ from `*_s_filteredJunctions.bed` |
| `pytorch/torch-2.1.2+cpu-*.whl` | PyTorch | 2.1.2+cpu | Runtime for DeepTAP and TABR-BERT |
| `ORFfinder/ORFfinder.gz` | ORFfinder | 0.4.3 | ORF prediction (`-s 0 -ml 30`); falls back to an NCBI download if absent |
| `CPC2/` | CPC2 | snapshot (0.1) | Coding-potential filter, second opinion |

Sources are the upstream project pages: JCAST
https://github.com/chaolinzhanglab/JCAST, CPAT
https://github.com/liguowang/cpat, IRESfinder
https://github.com/xiaofengsong/IRESfinder, find_circ
https://github.com/marvin-jens/find_circ, CIRI2
https://sourceforge.net/projects/ciri/, circRNA_finder
https://github.com/orzechoj/circRNA_finder, ORFfinder
https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/ORFfinder/, CPC2
http://cpc2.cbi.pku.edu.cn.

### From conda and pip (no directory needed)

`envs/*.yaml` pins these; `Dockerfile.base` resolves them at build time. The version
shown is what the solver picked for `ncpeak/base:0.8`.

| Tool | Version | Role |
|---|---|---|
| STAR | 2.7.10b | Splice-aware aligner (`stage1`); pinned to the paper's version |
| samtools | 1.21 | BAM sorting and indexing |
| subread (featureCounts) | 2.0.6 | Read counting over GTF features |
| bedtools | 2.31.1 | Interval arithmetic over junctions |
| bowtie2 | 2.5.4 | Aligner for the circRNA indices |
| bwa | 0.7.18-r1243 | Aligner for the circRNA indices |
| rMATS | 4.0.2 | Alternative-splicing events; py27 environment |
| CIRCexplorer2 | 2.3.8 | circRNA caller; via PyPI |
| arcasHLA | 0.6.0 | HLA typing (`stage3`); bioconda package `arcas-hla` |
| DESeq2 | 1.34.0 | Differential expression; R 4.1.3 image |
| pytorch-lightning | 2.1.4 | DeepTAP dependency |
| biopython | 1.88 | FASTA handling |
| scikit-learn | 1.7.2 | Model inference helpers |

### Licence-restricted software (`refs/tools-restricted/`, mounted at run time)

These cannot be redistributed, so nothing here is copied into the image. The DTU
tools require an academic licence: request a link, then unpack into the matching
directory.

| Tool | Version | Role | Where to get it |
|---|---|---|---|
| NetMHCpan | 4.1b | Peptide-MHC-I binding, EL_Rank < 2 | https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/ |
| NetChop | 3.1 | Proteasomal C-terminal cleavage | https://services.healthtech.dtu.dk/services/NetChop-3.1/ |
| DeepTAP | 1.0.1 | Tap-transport prediction | https://github.com/HanshiLiu/DeepTAP |
| TABR-BERT | model weights | TCR-pMHC binding | https://github.com/SQtheGreat/TABR-BERT |
| TRUST4 | not version-pinned | TCR/BCR assembly (`stage5`) | https://github.com/liulab-dfci/TRUST4 |
| FragPipe + MSFragger | external | MS-based validation (`stage4`) | https://fragpipe.nesvilab.org/ |

`stage4` is the one step that cannot run from inside the image: FragPipe is a
GUI-driven distribution invoked by the operator, not by the scripts.

## Data

`refs/data/` holds everything the pipeline reads at run time. None of it is
committed: it is either too large or carries its own licence. Sizes are the
uncompressed ones from a working tree.

| Item | Path under `refs/data/` | Size | Version | Source |
|---|---|---|---|---|
| Genome | `genome/GRCh38.primary_assembly.genome.fa.gz` | 806 M | GRCh38, GENCODE release 38 | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz |
| Annotation (current) | `annotation/gencode.v49.primary_assembly.annotation.gtf.gz` | 90 M | GENCODE v49 | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz |
| Annotation (circRNA) | `annotation/gencode.v44.primary_assembly.annotation.gtf.gz` | 48 M | GENCODE v44 | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.primary_assembly.annotation.gtf.gz |
| lncRNA annotation | `annotation/gencode.v49.long_noncoding_RNAs.gtf.gz` | 13 M | GENCODE v49 | https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.long_noncoding_RNAs.gtf.gz |
| circRNA indices | `circ_index/` | 12 G | built from the genome above | `scripts/build_circ_index.sh` |
| TRUST4 reference | `trust4/` | 7.5 M | IMGT human TR | https://github.com/liulab-dfci/TRUST4 |
| Reads | supplied per run (not under `refs/`) | 2x100 bp | GEO GSE89408 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE89408 |

`circ_index/` carries the decompressed `genome.fa` (3.0 G) plus the bowtie2 and bwa
indices built from it; it is generated, not downloaded, by `scripts/build_circ_index.sh`.
The STAR index is built into `work/result/stage1/star_index/` on first use (17 G) and
is likewise not part of `refs/`.

Two GENCODE releases are needed on purpose: the circRNA branch was validated against
v44 coordinates, while the AS/lncRNA branches use v49.

## Running a stage

The scripts expect four roots. Only `WORK_ROOT` needs to be writable.

```bash
export REF_ROOT=/path/to/refs        # genome, annotation, indexes, models (read-only)
export DATA_ROOT=/path/to/data       # raw reads and MS input (read-only)
export WORK_ROOT=/path/to/work       # intermediates and results (writable)
export IMAGE=ncpeak/r:0.3            # override per stage if needed
```

Then:

```bash
docker/scripts/run_stage.sh stage1              # transcriptome identification
docker/scripts/run_stage.sh stage2              # ORF prediction
docker/scripts/run_stage.sh stage3              # HLA-I binding prediction
docker/scripts/run_stage.sh stage4              # MS integration and attribution
docker/scripts/run_stage.sh stage5              # antigen processing + TCR
docker/scripts/run_stage.sh verify              # input / anchor checks
docker/scripts/run_stage.sh help                # usage
```

`run_stage.sh` calls `setup_links.sh` first. Much of the upstream code hardcodes
relative paths (`./software`, `./reference`, ...), so the work directory is linked
into a fixed layout before the stage starts.

For an interactive container:

```bash
export REF_ROOT=/path/to/refs
export DATA_ROOT=/path/to/data
docker compose -f docker/compose.yaml run --rm shell
```

Outputs are owned by whoever the container runs as. On a shared machine pass
`--user "$(id -u):$(id -g)"` to `docker run`, or the results end up root-owned.

## Small runnable case

For a self-contained example, see [`examples/README.md`](../examples/README.md).
[`examples/minimal_lncrna/`](../examples/minimal_lncrna/README.md) runs in about
9 minutes on 16 cores (22 s without NetMHCpan) and exercises ORF prediction,
coding filtering and NetMHCpan binding on a fixed input — the fastest way to
confirm an image is usable.