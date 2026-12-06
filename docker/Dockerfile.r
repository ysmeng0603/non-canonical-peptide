# syntax=docker.m.daocloud.io/docker/dockerfile:1.7
# Bioconductor layer: DESeq2 1.34.0 (Bioc 3.14) + Biostrings/AnnotationDbi/org.Hs.eg.db
# Prerequisite: the base image already has R 4.1 from envs/env_r41.yaml plus every
#       CRAN package available as a binary,
#       so this file only builds the Bioc packages that *must* be compiled from source
#       and touches the compiler as little as possible.
# Build: cd docker && ./build-r.sh   (BASE_TAG can be overridden; defaults to ncpeak/base:0.3)
#
# Note: buildkit will not resolve a local image without going through Docker Hub, so a
# local registry is used (build-r.sh sets it up).
ARG BASE_TAG=0.3
FROM 127.0.0.1:5000/ncpeak/base:${BASE_TAG}

# Important: r41/bin must come first in PATH. R's Makeconf invokes
# x86_64-conda-linux-gnu-cc / -c++ by bare name and finds them only via PATH; conda install
# does not add an env's bin to PATH automatically.
ENV RENV=/opt/conda/envs/r41 \
    MAKEFLAGS=-j4 \
    NCPUS=4 \
    PATH=/opt/conda/envs/r41/bin:${PATH} \
    CC=/opt/conda/envs/r41/bin/x86_64-conda-linux-gnu-cc \
    CXX=/opt/conda/envs/r41/bin/x86_64-conda-linux-gnu-c++ \
    FC=/opt/conda/envs/r41/bin/x86_64-conda-linux-gnu-gfortran \
    LDFLAGS="-Wl,-rpath,/opt/conda/envs/r41/lib" 

# R comes from conda with `-c conda-forge enblocal`: declare the conda toolchain explicitly
RUN set -eux; \
    "${RENV}/bin/Rscript" -e 'cat("R:", R.version.string, "\n")'

# ---------- Bioconductor 3.14 ----------
RUN set -eux; \
    "${RENV}/bin/Rscript" -e ' \
      options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"), \
              BioC_mirror = "https://mirrors.westlake.edu.cn/bioconductor"); \
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", Ncpus = 4); \
      BiocManager::install(version = "3.14", ask = FALSE, update = FALSE); \
      BiocManager::install(c("DESeq2", "Biostrings", "AnnotationDbi", "org.Hs.eg.db"), \
                           ask = FALSE, update = FALSE, Ncpus = 4); \
    '

# ---------- Check: versions must match the paper exactly ----------
RUN set -eux; \
    "${RENV}/bin/Rscript" -e ' \
      suppressPackageStartupMessages({ \
        library(DESeq2); library(Biostrings); library(AnnotationDbi); library(org.Hs.eg.db) \
      }); \
      cat("R:", R.version.string, "\n"); \
      cat("DESeq2:", as.character(packageVersion("DESeq2")), "\n"); \
      cat("BiocVersion:", as.character(BiocManager::version()), "\n"); \
      cat("org.Hs.eg.db:", as.character(packageVersion("org.Hs.eg.db")), "\n"); \
      stopifnot(as.character(packageVersion("DESeq2")) == "1.34.0"); \
      cat("Bioc packages OK\n"); \
    '

WORKDIR /work
