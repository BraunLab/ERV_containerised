#!/bin/bash -ue

# Set paths
path=$(pwd)
bam="$1"
prefix="${bam%.A*}"
out="$path/erv_natmed_results"
mkdir -p "$out"
DIR="$out/$prefix"
mkdir -p "$DIR"
op="$DIR/$prefix"
reference="/gpfs/gibbs/pi/braun/workflows/ERV/eNM_ref"

# Step 1: Sort BAM by name
apptainer exec enm.sif samtools sort -@ ${SLURM_CPUS_PER_TASK:-8} -n -o "${op}.sorted_by_name.bam" $bam
# Step 2: BAM to FASTQ
apptainer exec enm.sif python /home/dp935/project/ERVtools/erv-pipe/write2fq.py "${op}.sorted_by_name.bam"
echo "2. write2fq.py:"
ls -lhtr $DIR
wc -l "$DIR/single.fq"
rm "${op}.sorted_by_name.bam"*

# Step 3: Align to human transcriptome
apptainer exec enm.sif bowtie2 -p 8 -t -x $reference/human_index -1 $DIR/pair1.fq -2 $DIR/pair2.fq -S $DIR/alignment_human.sam
echo "3. aligned_to_human_transcripts:"
ls -lhtr $DIR/

echo " Step 4: Filter humanX"
apptainer exec enm.sif python $reference/filter_humanX.py $DIR/
ls -lhtr $DIR/
rm "$DIR/"{*.fq,alignment_human.sam}

# Step 4 sanity check
apptainer exec enm.sif samtools view $DIR/properpair_keep.sam | cut -f1 | sort | uniq > $DIR/keep_names.txt
apptainer exec enm.sif samtools view $DIR/properpair_filtered.sam | cut -f1 | sort | uniq > $DIR/filtered_names.txt
comm -12 $DIR/keep_names.txt $DIR/filtered_names.txt | wc -l

# Step 5: Extract single_pm
apptainer exec enm.sif samtools view $DIR/properpair_keep.sam | grep "AS:i:0" | cut -f1 | sort | uniq > $DIR/single_pm_names.txt

# Step 6: Sort by name
apptainer exec enm.sif samtools sort -n -o $DIR/alignment_merge_byname.sam $DIR/properpair_keep.sam
ls -lhtr $DIR/
rm "$DIR/"{properpair_filtered.sam,properpair_human_sc.sam,properpair_keep.sam}

# Step 7: FASTQ conversion
apptainer exec enm.sif python $reference/write2fq_human.py $DIR/
ls -lhtr $DIR/
rm "$DIR/alignment_merge_byname.sam"
wc -l "$DIR/hervS.fq"

# Step 8: Align to HERV index
apptainer exec enm.sif bowtie2 -p 8 -t -a --no-unal -x $reference/herv_index -1 $DIR/herv1.fq -2 $DIR/herv2.fq -S $DIR/alignment.sam
ls -lhtr $DIR/
rm "$DIR/"{*.fq,*.fa}

# Step 9: Separate proper pairs
apptainer exec enm.sif samtools view -h -f2 -o $DIR/properpair.sam -U $DIR/single.sam $DIR/alignment.sam
ls -lhtr $DIR/
rm "$DIR/alignment.sam"

# Step 10: Filter paired alignments
apptainer exec enm.sif python $reference/filter_alignments_hervquant.py $DIR/
ls -lhtr $DIR/
rm "$DIR/"{properpair.sam,single.sam}

# Step 11: Filter single_pm
cat "$DIR/"{pair_names.txt,single_pm_names.txt} | sort | uniq > $DIR/single_filtered_names.txt
apptainer exec enm.sif samtools view $DIR/single_pm_old.sam | cut -f1 | sort | uniq > $DIR/single_pm_old_names.txt
comm -23 $DIR/single_pm_old_names.txt $DIR/single_filtered_names.txt > $DIR/single_pm.txt
apptainer exec enm.sif samtools sort -n -o $DIR/single_pm_sorted.sam $DIR/single_pm_old.sam
apptainer exec enm.sif python $reference/filter_single.py $DIR/
ls -lhtr $DIR/

# Step 12 loop (FIXED)
for type in properpair_pm properpair_1mm single_pm; do
    if [[ "$type" == "properpair_pm" ]]; then
        outname="pair"
    elif [[ "$type" == "properpair_1mm" ]]; then
        outname="pair1mm"
    else
        outname="single"
    fi

    apptainer exec enm.sif htseq-count --stranded=no --mode=union --nonunique=all \
        --secondary-alignments=score --supplementary-alignments=score -a 0 -t gene -r name \
        --samout=$DIR/${outname}_count.sam $DIR/$type.sam $reference/hervquant.gtf > $DIR/${outname}_count.txt
done

apptainer exec enm.sif samtools flagstat $bam > $DIR/stats.txt

# Step 13: Count reads (keep duplicates)
apptainer exec enm.sif python $reference/count_reads_hervquant.py $DIR/
ls -lhtr $DIR/
rm "$DIR/"{*_count.sam,*_count.txt}
mv "$DIR/"{score.txt,"$prefix.score.keepdup.txt"}
mv "$DIR/"{score_pair.txt,"$prefix.score_pair.keepdup.txt"}
mv "$DIR/"{score_all.txt,"$prefix.score_all.keepdup.txt"}

# Step 14: Remove duplicates
for type in properpair_pm properpair_1mm single_pm; do
    apptainer exec enm.sif samtools sort -o $DIR/${type}.sortbycoord.sam $DIR/${type}.sam
done

apptainer exec enm.sif python $reference/change_read_flags.py $DIR/

for type in properpair_pm properpair_1mm single_pm; do
    apptainer exec enm.sif java -jar $reference/picard.jar MarkDuplicates \
        I=$DIR/${type}.sortbycoord.changeflag.sam O=$DIR/${type}.rmdup.sam \
        M=$DIR/${type}.metrics.txt ASO=coordinate REMOVE_DUPLICATES=true

    apptainer exec enm.sif samtools sort -n -o $DIR/${type}.sam $DIR/${type}.rmdup.sam
done

rm "$DIR/"{*.sortbycoord.sam,*.sortbycoord.changeflag.sam,*.rmdup.sam}

# Step 15: HTSeq (after rmdup)(FIXED)
for type in properpair_pm properpair_1mm single_pm; do
    if [[ "$type" == "properpair_pm" ]]; then
        outname="pair"
    elif [[ "$type" == "properpair_1mm" ]]; then
        outname="pair1mm"
    else
        outname="single"
    fi

    apptainer exec enm.sif htseq-count --stranded=no --mode=union --nonunique=all \
        --secondary-alignments=score --supplementary-alignments=score -a 0 -t gene -r name \
        --samout=$DIR/${outname}_count.sam $DIR/$type.sam $reference/hervquant.gtf > $DIR/${outname}_count.txt
done


# Step 16: Count reads (after rmdup)
apptainer exec enm.sif python $reference/count_reads_hervquant.py $DIR/
ls -lhtr $DIR/
rm "$DIR/"{properpair_pm.sam,properpair_1mm.sam,single_pm.sam}

mv "$DIR/"{score.txt,"$prefix.score.rmdup.txt"}
mv "$DIR/"{score_pair.txt,"$prefix.score_pair.rmdup.txt"}
mv "$DIR/"{score_all.txt,"$prefix.score_all.rmdup.txt"}
mv "$DIR/stats.txt" "$DIR/$prefix.stats.txt"

# Final cleanup
rm -f "$DIR/"{*_count.txt,*_count.sam,*_names.txt,single_pm_old.sam,single_pm_sorted.sam,*metrics.txt,single_pm.txt,*.stats.txt}
echo "Final output files:"
ls -lhtr $DIR/
