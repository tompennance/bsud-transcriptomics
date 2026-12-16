#!/bin/bash

COUNT_DIR="/nfs5/IB/Blouin_Lab/steinauer/analysis/mrnaseq_analysis/Counts_Smansoni_v10_RF"

cd "$COUNT_DIR" || exit 1

# All sample count files, in alphabetical order.
count_files=(K*_reads.count)

########################################
# Create All_reads.count
########################################

# Write header.
printf "GenID" > All_reads.count

for file in "${count_files[@]}"
do
    sample=${file%_reads.count}
    printf "\t%s" "$sample" >> All_reads.count
done

printf "\n" >> All_reads.count

# Start with the gene ID column from the first sample.
awk -F "\t" '$1 !~ /^__/ {print $1}' \
    "${count_files[0]}" > All_reads_body.tmp

# Add the count column from every sample.
for file in "${count_files[@]}"
do
    echo "Adding $file"

    awk -F "\t" '$1 !~ /^__/ {print $2}' \
        "$file" > sample_counts.tmp

    paste All_reads_body.tmp sample_counts.tmp \
        > All_reads_next.tmp

    mv All_reads_next.tmp All_reads_body.tmp
done

cat All_reads_body.tmp >> All_reads.count

rm All_reads_body.tmp sample_counts.tmp

########################################
# Create HTSeq summary table
########################################
########################################
# Create HTSeq summary table
########################################

printf "Sample\tAssigned_to_genes\t__no_feature\t__ambiguous\t__too_low_aQual\t__not_aligned\t__alignment_not_unique\tTotal_processed\tAssigned_percent\tMultimapping_percent\n" \
    > HTSeq_count_summary.tsv

for file in "${count_files[@]}"
do
    sample=${file%_reads.count}

    awk -F "\t" -v sample="$sample" '
        $1 !~ /^__/ {
            assigned += $2
        }

        $1 == "__no_feature" {
            no_feature = $2
        }

        $1 == "__ambiguous" {
            ambiguous = $2
        }

        $1 == "__too_low_aQual" {
            low_quality = $2
        }

        $1 == "__not_aligned" {
            not_aligned = $2
        }

        $1 == "__alignment_not_unique" {
            multi = $2
        }

        END {
            total = assigned + no_feature + ambiguous + low_quality + not_aligned + multi

            if (total > 0) {
                assigned_pct = 100 * assigned / total
                multi_pct = 100 * multi / total
            } else {
                assigned_pct = 0
                multi_pct = 0
            }

            printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.2f\t%.2f\n", sample, assigned, no_feature, ambiguous, low_quality, not_aligned, multi, total, assigned_pct, multi_pct
        }
    ' "$file" >> HTSeq_count_summary.tsv
done

echo "Created: ${COUNT_DIR}/HTSeq_count_summary.tsv"

echo
echo "Created:"
echo "${COUNT_DIR}/All_reads.count"
echo "${COUNT_DIR}/HTSeq_count_summary.tsv"
