#!/usr/bin/env bash
# Install the nf-core components this design uses (run from the pipeline root; needs nf-core/tools >= 3.3).
set -euo pipefail
modules=(
  fastp                                 # 1. QC (all platforms, Scylla settings)
  deacon/index deacon/filter            # 2. Deacon
  minimap2/align                        # 3. alignment (all platforms: sr, map-ont, map-hifi)
  samtools/fastq                        # 3. split mapped / unmapped
  kraken2/kraken2 krakentools/extractkrakenreads   # 4. Kraken2 screen
  untar find/concatenate seqkit/stats multiqc      # utilities
)
for m in "${modules[@]}"; do nf-core modules install "$m"; done
nf-core subworkflows install utils_nfschema_plugin