#!/bin/bash -ue

###############################################################################
# HERVquant v1.0 - BAM-to-Salmon quantification pipeline using Singularity    #
# Author: dp935                                                               #
# Description: Converts BAM to FASTQ, re-aligns to hERV genome, filters,      #
# and quantifies with Salmon.                                                #
###############################################################################

#-------------------------------#
#         Setup Paths           #
#-------------------------------#

# Working directory and inputs
WORKDIR=$(pwd)
INPUT_BAM=$1
BASENAME=$(basename "${INPUT_BAM%.A*}")
OUTDIR="${WORKDIR}/hervQuant_results/${BASENAME}"

# Reference directory
REFERENCE_DIR="/gpfs/gibbs/pi/braun/workflows/ERV/hQ_ref"

# Create output directory
mkdir -p $OUTDIR

#-------------------------------#
#     Index BAM File            #
#-------------------------------#

echo "Indexing BAM..."
time apptainer exec hq.sif samtools index $INPUT_BAM

#-------------------------------#
#     Convert BAM to FASTQ      #
#-------------------------------#

echo "Converting BAM to FASTQ..."
time apptainer exec hq.sif gatk --java-options "-Xmx35G -XX:ParallelGCThreads=5" SamToFastq \
    -I $INPUT_BAM \
    -NON_PF true \
    --VALIDATION_STRINGENCY SILENT \
    -F "$OUTDIR/${BASENAME}_1.fastq" \
    -F2 "$OUTDIR/${BASENAME}_2.fastq"

echo "Compressing FASTQ files..."
time apptainer exec hq.sif pigz "$OUTDIR/${BASENAME}"_*.fastq

FASTQ1="$OUTDIR/${BASENAME}_1.fastq.gz"
FASTQ2="$OUTDIR/${BASENAME}_2.fastq.gz"

#-------------------------------#
#         STAR Alignment        #
#-------------------------------#

echo "Aligning with STAR..."
time apptainer exec hq.sif STAR \
    --genomeDir $REFERENCE_DIR \
    --outFileNamePrefix $OUTDIR/${BASENAME} \
    --runThreadN ${SLURM_CPUS_PER_TASK} \
    --outFilterMultimapNmax 10 \
    --outFilterMismatchNmax 7 \
    --readFilesCommand zcat \
    --readFilesIn $FASTQ1 $FASTQ2

# Clean up FASTQs after alignment
rm $FASTQ1 $FASTQ2

#-------------------------------#
#     Filter HERV Mapped Reads  #
#-------------------------------#

SAM_FILE="$OUTDIR/${BASENAME}Aligned.out.sam"
FILTERED_BAM="$OUTDIR/${BASENAME}.Aligned.sorted.filtered.bam"

echo "Filtering SAM for HERV reads..."
sed '/uc.*/d' $SAM_FILE \
  | apptainer exec hq.sif samtools view -@ ${SLURM_CPUS_PER_TASK} -Shu - \
  | apptainer exec hq.sif samtools sort -@ ${SLURM_CPUS_PER_TASK} -o $FILTERED_BAM

rm $SAM_FILE

#-------------------------------#
#     Salmon Quantification     #
#-------------------------------#

echo "Running Salmon quantification..."
time apptainer exec hq.sif salmon quant \
    -t "$REFERENCE_DIR/hervquant_final_reference.fa" \
    -l ISF \
    -a $FILTERED_BAM \
    -o $OUTDIR \
    -p ${SLURM_CPUS_PER_TASK}

# Optional cleanup
rm $FILTERED_BAM
rm $OUTDIR/${BASENAME}Log*
rm -r $OUTDIR/logs $OUTDIR/libParams $OUTDIR/aux_info
rm *.out.tab cmd_info.json

echo "Pipeline completed for: $BASENAME"
