#!/bin/bash
# Condor-job executable for one Canopy Nextflow head process.
# Submitted via pipeline.condor (universe = local) so it runs ON the submit
# node (scarcity-ap-1) where Nextflow can reach the HTCondor schedd.
#
# Unlike run_pipeline.sh, this does NOT use nohup/backgrounding: Condor owns
# the process lifecycle, so Nextflow must run in the FOREGROUND. If it were
# backgrounded, Condor would see the wrapper exit and tear the job down,
# killing the Nextflow head. Stdout/stderr are captured by Condor (see the
# output/error lines in pipeline.condor).
set -euo pipefail

export HOME=/mnt/cephfs/linuxhome/benucci
CONDA_ENV="${HOME}/.conda/envs/nextflow"
PROJECT_DIR=/mnt/cephfs/linuxhome/benucci/Canopy
export JAVA_HOME="${CONDA_ENV}"
export PATH="${PROJECT_DIR}/bin:${CONDA_ENV}/bin:${PATH}"

cd "${PROJECT_DIR}"

sample="${1:?Usage: $0 SAMPLE}"
case "${sample}" in
    B11077|BTx2932|F07020|F10702|F25101) ;;
    *) echo "ERROR: unknown sample '${sample}'" >&2; exit 2 ;;
esac

# Concurrent Nextflow head processes need independent launch directories,
# because Nextflow stores the session lock in <launchDir>/.nextflow/.
RUN_DIR="${PROJECT_DIR}/.canopy-run-${sample}${WORK_SUFFIX:-}"
mkdir -p "${RUN_DIR}"
cd "${RUN_DIR}"

# All five FASTQs mix the native run 4704P (barcodes 17-21) with Rapid runs (barcodes 01-05).
DORADO_KIT="barcode17=SQK-NBD114-24,barcode18=SQK-NBD114-24,barcode19=SQK-NBD114-24,barcode20=SQK-NBD114-24,barcode21=SQK-NBD114-24,SQK-RBK114-24"

echo "=== Starting ${sample} ==="
exec "${CONDA_ENV}/bin/nextflow" run "${PROJECT_DIR}/main.nf" \
    -profile condor \
    --reads "${PROJECT_DIR}/reads/${sample}/" \
    --cp_ref "${PROJECT_DIR}/refs/sorghum/sorghum_cp_NC008602.fasta" \
    --mt_ref "${PROJECT_DIR}/refs/sorghum/sorghum_mt_NC008360.fasta" \
    --nuclear_ref "${PROJECT_DIR}/refs/sorghum/Sbicolor_730_v5.0.fa" \
    --outdir "${PROJECT_DIR}/results_${sample}${OUTDIR_SUFFIX:-}" \
    -w "${PROJECT_DIR}/nf-work-${sample}${WORK_SUFFIX:-}" \
    --organelle_assembler "${ORGANELLE_ASSEMBLER:-auto}" \
    --nuclear_assembler "${NUCLEAR_ASSEMBLER:-hifiasm}" \
    --read_trimming dorado \
    --dorado_kit "${DORADO_KIT}" \
    --run_qualimap true \
    --run_blobtools true \
    --run_kraken2 true \
    --flag_contaminants true \
    --verify_sylph true \
    --verify_blast true \
    --fcs_screen true \
    --final_assembly "${FINAL_ASSEMBLY:-medaka}" \
    ${CANOPY_EMAIL:+--email "$CANOPY_EMAIL"} \
    -resume
