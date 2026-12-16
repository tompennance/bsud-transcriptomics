#!/bin/bash
#SBATCH --partition=all.q
#SBATCH --job-name=build_hisat2_refs
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mem=96G
#SBATCH --cpus-per-task=8

set -euo pipefail

THREADS="${SLURM_CPUS_PER_TASK}"

echo "Making directories"
mkdir -p /nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/hisat2_reference/bsud_v2024
mkdir -p /nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/hisat2_reference/sman_v10
echo "snail files"
snail_fa=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/Bsud111_ccs_assembly.fasta
snail_gtf=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/Bsudanica_annotation_polyA_v2024.gtf
snail_ss=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/hisat2_reference/bsud_v2024/Splice_sites.ss
snail_exon=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/hisat2_reference/bsud_v2024/Exon_sites.exon
snail_ref=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/biomphalaria/hisat2_reference/bsud_v2024/Genome.ref
echo "parasite files"
parasite_fa=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/schistosoma_mansoni.PRJEA36577.WBPS19.genomic.fa
parasite_gtf=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/schistosoma_mansoni.PRJEA36577.WBPS19.annotations.gtf
parasite_ss=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/hisat2_reference/sman_v10/Splice_sites.ss
parasite_exon=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/hisat2_reference/sman_v10/Exon_sites.exon
parasite_ref=/nfs5/IB/Blouin_Lab/steinauer/users/tom/ref_genomes/schistosoma/hisat2_reference/sman_v10/Genome.ref

echo "Making HISAT Reference biomphalaria"
#gffread -T -o $work_folder"/HISAT2_"$function_descriptor"/Reference/anot.gtf" $function_gff
hisat2_extract_splice_sites.py $snail_gtf > $snail_ss
hisat2_extract_exons.py $snail_gtf > $snail_exon

echo "Making HISAT Index biomphalaria"
hisat2-build -q -p $THREADS $snail_fa --ss $snail_ss --exon $snail_exon $snail_ref

echo "Making HISAT Reference schistosoma"
#gffread -T -o $work_folder"/HISAT2_"$function_descriptor"/Reference/anot.gtf" $function_gff
hisat2_extract_splice_sites.py $parasite_gtf > $parasite_ss
hisat2_extract_exons.py $parasite_gtf > $parasite_exon

echo "Making HISAT Index schistosoma"
hisat2-build -q -p $THREADS $parasite_fa --ss $parasite_ss --exon $parasite_exon $parasite_ref
