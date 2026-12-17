#!/bin/bash
# Stage the small, single-sample dataset used for Module 2 Session 1's live
# assembly demo. Reproducible from the already-downloaded full subset
# (Module2_MetaG/raw_reads/, see M2_sample_selection.tsv) - just symlinks the
# chosen sample under the R1/R2 naming M2_S1_reads_to_contigsDB.ipynb expects.
#
# Sample choice (Dec 2026): Input_HvSC_B4 (SRR29710019) - the barley
# inoculum (HvSC) sequenced directly, no plant host, ~2.57 M read pairs,
# subsampled to 1 M pairs so MEGAHIT finishes in class. Using HvSC ties the live
# assembly to the HvSC storyline of Sessions 2-3. Tested 2026-12-17 on 4 cores:
# ~15 min end to end, 3,036 contigs >= 1 kb, N50 1.8 kb, 90 Bacteria_71 hits.
#
# Earlier choices, kept for the record: SRR29710015 (Input_LjSC_B3, ~133 K
# reads) gave zero single-copy gene hits; SRR29710017 (Input_LjSC_B2, ~375 K
# pairs) gave 388 contigs and 9 Bacteria_71 hits.
#
# Needs seqtk (in the anvio-9 env). Optional: COURSE_DIR=/shared/27221 also
# copies the result into the shared course folder.
set -euo pipefail

MODULE2_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SAMPLE="SRR29710019"
N_PAIRS=1000000
SEED=42

SRC_DIR="${MODULE2_DIR}/raw_reads"
DEST_DIR="${MODULE2_DIR}/raw_reads_subsampled"

if [ ! -f "${SRC_DIR}/${SAMPLE}_1.fastq.gz" ]; then
    echo "ERROR: ${SRC_DIR}/${SAMPLE}_1.fastq.gz not found."
    echo "Run submit_download.sh first to fetch the full M2_sample_selection.tsv subset."
    exit 1
fi

mkdir -p "${DEST_DIR}"
for R in 1 2; do
    # same seed for R1 and R2 keeps the pairs together
    seqtk sample -s ${SEED} "${SRC_DIR}/${SAMPLE}_${R}.fastq.gz" ${N_PAIRS} | gzip > "${DEST_DIR}/${SAMPLE}_R${R}.fastq.gz"
done

if [ -n "${COURSE_DIR:-}" ]; then
    mkdir -p "${COURSE_DIR}/module2/session1/raw_reads_subsampled"
    cp "${DEST_DIR}/${SAMPLE}"_R?.fastq.gz "${COURSE_DIR}/module2/session1/raw_reads_subsampled/"
    cp "${MODULE2_DIR}/coassembly56/depletion_summary.tsv" "${COURSE_DIR}/module2/session1/"
    chmod -R a+rX "${COURSE_DIR}/module2/session1"
fi

echo "Staged ${SAMPLE} (${N_PAIRS} pairs) into ${DEST_DIR}"
ls -la "${DEST_DIR}"
