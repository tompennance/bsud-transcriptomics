#!/bin/bash
#SBATCH --partition=all.q
#SBATCH --job-name=rnaseq_RF
#SBATCH --output=%x_%A_%a.out
#SBATCH --error=%x_%A_%a.err
#SBATCH --mem=32G
#SBATCH --cpus-per-task=4
#SBATCH --array=0-99%20

set -euo pipefail

############################################
# Pipeline switches
############################################

TRIM=FALSE
ALIGN_SNAIL=TRUE
COUNT_SNAIL=TRUE
ALIGN_PARASITE=TRUE
COUNT_PARASITE=TRUE

############################################
# General paths
############################################

SAMPLE_DIR="/nfs5/IB/Blouin_Lab/archive/steinauer/data/mrnaseq/usftp21.novogene.com/raw_data"
WORK_DIR="/nfs5/IB/Blouin_Lab/steinauer/analysis/mrnaseq_analysis"
TRIMMED_DIR="${WORK_DIR}/trimmed_reads"
ADAPTERS="${WORK_DIR}/TruSeq3-PE-2.fa"
THREADS="${SLURM_CPUS_PER_TASK}"

############################################
# B. sudanica reference
############################################

SNAIL_REF_DIR="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/hisat2_reference/bsud_v2024"
SNAIL_FASTA="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/Bsud111_ccs_assembly.fasta"
SNAIL_GTF="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/Bsudanica_annotation_polyA_v2024.gtf"
SNAIL_INDEX="${SNAIL_REF_DIR}/Genome.ref"
SNAIL_BAM_DIR="${WORK_DIR}/HISAT2_Bsud_RF"
SNAIL_COUNT_DIR="${WORK_DIR}/Counts_Bsud_RF"

############################################
# S. mansoni reference
############################################

PARASITE_REF_DIR="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/hisat2_reference/sman_v10"
PARASITE_FASTA="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/schistosoma_mansoni.PRJEA36577.WBPS19.genomic.fa"
# The below parasite gtf was adapted from the WBPS19 schistosoma_mansoni.PRJEA36577.WBPS19.annotations.gff3 by converting to a gtf:
# gffread input.gff -T -o output.gtf
# and then fixing exons that contained no gene_id in the annotation attribute using the script:
# /nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/fix_gtf_exons.sh
PARASITE_GTF="/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/schistosoma_mansoni.PRJEA36577.WBPS19.htseq.gtf"
PARASITE_INDEX="${PARASITE_REF_DIR}/Genome.ref"
PARASITE_BAM_DIR="${WORK_DIR}/HISAT2_Smansoni_v10_RF"
PARASITE_COUNT_DIR="${WORK_DIR}/Counts_Smansoni_v10_RF"

############################################
# Create output directories
############################################

mkdir -p \
    "${TRIMMED_DIR}" \
    "${SNAIL_BAM_DIR}" \
    "${SNAIL_COUNT_DIR}" \
    "${PARASITE_BAM_DIR}" \
    "${PARASITE_COUNT_DIR}"

############################################
# Select sample
############################################

mapfile -t SAMPLE_FILES < <(
    find "${SAMPLE_DIR}" \
        -mindepth 1 \
        -maxdepth 1 \
        -type d \
        -printf '%f\n' \
    | grep '^K' \
    | sort
)

SAMPLE="${SAMPLE_FILES[$SLURM_ARRAY_TASK_ID]}"

READ_1="${TRIMMED_DIR}/${SAMPLE}_trimmed_read_1P.gz"
READ_2="${TRIMMED_DIR}/${SAMPLE}_trimmed_read_2P.gz"

echo "Sample: ${SAMPLE}"
echo "Read 1: ${READ_1}"
echo "Read 2: ${READ_2}"
echo "Started: $(date)"

############################################
# Optional trimming
############################################

if [[ "${TRIM}" == "TRUE" ]]
then
    echo "Trimming ${SAMPLE}"

    trimmomatic PE \
        -threads "${THREADS}" \
        "${SAMPLE_DIR}/${SAMPLE}/${SAMPLE}_1.fq.gz" \
        "${SAMPLE_DIR}/${SAMPLE}/${SAMPLE}_2.fq.gz" \
        -baseout "${TRIMMED_DIR}/${SAMPLE}_trimmed_read.gz" \
        "ILLUMINACLIP:${ADAPTERS}:2:30:10" \
        SLIDINGWINDOW:5:20 \
        MINLEN:25
fi

############################################
# Align and count B. sudanica
############################################

SNAIL_BAM="${SNAIL_BAM_DIR}/${SAMPLE}_alignment.bam"

if [[ "${ALIGN_SNAIL}" == "TRUE" ]]
then
    echo "Aligning ${SAMPLE} to B. sudanica"

    hisat2 \
        -p "${THREADS}" \
        --rna-strandness RF \
        -x "${SNAIL_INDEX}" \
        -1 "${READ_1}" \
        -2 "${READ_2}" \
        --summary-file "${SNAIL_BAM_DIR}/${SAMPLE}_alignment.stats.txt" \
    | samtools sort \
        -@ "${THREADS}" \
        -O BAM \
        -o "${SNAIL_BAM}"

    samtools index "${SNAIL_BAM}"
fi

if [[ "${COUNT_SNAIL}" == "TRUE" ]]
then
    echo "Counting B. sudanica genes for ${SAMPLE}"

    htseq-count \
        --format=bam \
        --order=pos \
        --stranded=reverse \
        --type=exon \
        --idattr=gene_id \
        --nonunique=none \
        "${SNAIL_BAM}" \
        "${SNAIL_GTF}" \
        > "${SNAIL_COUNT_DIR}/${SAMPLE}_reads.count"
fi

############################################
# Align and count S. mansoni
############################################

PARASITE_BAM="${PARASITE_BAM_DIR}/${SAMPLE}_Sm_alignment.bam"

if [[ "${ALIGN_PARASITE}" == "TRUE" ]]
then
    echo "Aligning ${SAMPLE} to S. mansoni"

    hisat2 \
        -p "${THREADS}" \
        --rna-strandness RF \
        -x "${PARASITE_INDEX}" \
        -1 "${READ_1}" \
        -2 "${READ_2}" \
        --summary-file "${PARASITE_BAM_DIR}/${SAMPLE}_Sm_alignment.stats.txt" \
    | samtools sort \
        -@ "${THREADS}" \
        -O BAM \
        -o "${PARASITE_BAM}"

    samtools index "${PARASITE_BAM}"
fi

if [[ "${COUNT_PARASITE}" == "TRUE" ]]
then
    echo "Counting S. mansoni genes for ${SAMPLE}"

    htseq-count \
        --format=bam \
        --order=pos \
        --stranded=reverse \
        --type=exon \
        --idattr=gene_id \
        --nonunique=none \
        "${PARASITE_BAM}" \
        "${PARASITE_GTF}" \
        > "${PARASITE_COUNT_DIR}/${SAMPLE}_Sm_reads.count"
fi

echo "Completed ${SAMPLE}: $(date)"
