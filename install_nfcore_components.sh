#!/usr/bin/env bash
# Install the nf-core components this pipeline uses. Run from the pipeline root.
# Needs nf-core/tools >= 3.3, which needs Python >= 3.9. Easiest in its own environment:
#   micromamba create -n nf-core -c conda-forge -c bioconda python=3.12 "nf-core>=3.3"
#   micromamba activate nf-core
set -euo pipefail

command -v nf-core >/dev/null || { echo "nf-core not found; see the comment at the top of this script." >&2; exit 1; }
if ! python3 -c 'import sys; sys.exit(0 if sys.version_info >= (3, 9) else 1)' 2>/dev/null \
   || ! nf-core --version >/dev/null 2>&1; then
    echo "nf-core/tools does not run in this environment (it needs Python >= 3.9)." >&2
    echo "Create a fresh one: micromamba create -n nf-core -c conda-forge -c bioconda python=3.12 'nf-core>=3.3'" >&2
    exit 1
fi

# Must run from the redesigned pipeline root, not an older checkout
cd "$(dirname "$0")"
if [ ! -f main.nf ] || [ ! -f .nf-core.yml ] || grep -q 'check_max' nextflow.config; then
    echo "Run this from the redesigned pipeline folder (the one with main.nf and .nf-core.yml)." >&2
    exit 1
fi

modules=(
  fastp                                            # 1. QC (all platforms, Scylla settings)
  deacon/index deacon/filter                       # 2. Deacon
  minimap2/align                                   # 3. alignment (sr, map-ont, map-hifi)
  samtools/fastq                                   # 3. split mapped / unmapped
  diamond/makedb diamond/blastx                    # 4. DIAMOND (blastx vs reference proteins)
  kraken2/kraken2 krakentools/extractkrakenreads   # 5. Kraken2 removal
  wgsim                                            # validation: Illumina read simulation
  untar find/concatenate seqkit/stats multiqc      # utilities
)
subworkflows=( utils_nfschema_plugin )

# Safe to re-run: components already present are skipped (or updated with --update),
# so only new ones (e.g. after a pipeline change adds a module) are installed.
#   bash install_nfcore_components.sh            install missing components only
#   bash install_nfcore_components.sh --update   also update installed ones to the latest version
update=false
[ "${1:-}" = "--update" ] && update=true

install_or_skip() {   # $1 = modules | subworkflows, $2 = component name
    local kind=$1 name=$2
    if [ -f "${kind}/nf-core/${name}/main.nf" ]; then
        if $update; then
            echo "Updating ${kind%s} ${name}"
            nf-core "$kind" update "$name"
        else
            echo "Skipping ${kind%s} ${name} (already installed)"
        fi
    else
        echo "Installing ${kind%s} ${name}"
        nf-core "$kind" install "$name"
    fi
}

for m in "${modules[@]}";      do install_or_skip modules      "$m"; done
for w in "${subworkflows[@]}"; do install_or_skip subworkflows "$w"; done
