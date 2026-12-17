#提交vg giraffe 要求fastq存在，sort-bam临时文件不存在，结果文件gam不存在,临时文件files不存在---------------------------------------------------------------------------------------------------------------------
cd /Business/liangs/WGS6004/bam_vg_GRCh38/batch5
tail -n +2 "/Business/liangs/WGS6004/LC6004_batch5_bam2fastq.txt" | while read -r sample_name
do
  r1_fastq="/Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/$sample_name.R1.fastq.gz"
  sorted_bam_pattern="/Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/still_running"
  gam_file="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.surject.GRCh38.sorted.bam.bai"
  file="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/files.txt"
  if [[ -f "$r1_fastq" && ! -e $sorted_bam_pattern && ! -f "$gam_file" && ! -f "$file" ]]; then
    sbatch <<EOF
#!/bin/bash
#SBATCH -p kshcexclu20
#SBATCH -c 32
#SBATCH --mem=108g  
#SBATCH -J $sample_name.giraffe
#SBATCH -o /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name.giraffe.log

mkdir -p /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name
mkdir -p /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/tmp

cd /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name
printf "/Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/$sample_name.R1.fastq.gz\n/Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/$sample_name.R2.fastq.gz\n" > files.txt

/Business/liangs/software/kmc -k29 -m106 -okff -t32 -hp @files.txt tmp/reads tmp/ 
/Business/liangs/software/vg_1.61 haplotypes -v 2 -t 32 --diploid-sampling --include-reference \
    -i /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.hapl -k tmp/reads.kff \
    -g tmp/sampled.gbz /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.gbz
/Business/liangs/software/vg_1.61 giraffe -p -N $sample_name --read-group 'SM:$sample_name' -t 32 -Z tmp/sampled.gbz \
    -f /Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/$sample_name.R1.fastq.gz -f /Business/liangs/WGS6004/bam2fastq/batch5/$sample_name/$sample_name.R2.fastq.gz > $sample_name.gam
/Business/liangs/software/vg_1.61 surject --prune-low-cplx -N $sample_name --read-group 'SM:$sample_name' \
    -F /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.paths.sub \
    -x /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.xg --interleaved --max-frag-len 3000 -t 32 -b $sample_name.gam > $sample_name.surject.GRCh38.bam
samtools view -h $sample_name.surject.GRCh38.bam -@ 32 | sed 's/GRCh38#0#chr/chr/g' | samtools sort -m 2G -@ 32 - -o $sample_name.surject.GRCh38.sorted.bam
samtools index -@ 32 $sample_name.surject.GRCh38.sorted.bam
rm -r tmp/
rm $sample_name.surject.GRCh38.bam
rm files.txt

EOF
  else
    echo "Conditions not met for $sample_name: Either R1 fastq is missing, sorted BAM exists, or GAM file already exists."
  fi
done

#Re-alignment-------------------------------------------------
cd /Business/liangs/WGS6004/bam_vg_GRCh38/batch5
tail -n +2 "/Business/liangs/WGS6004/LC6004_batch5_bam2fastq.txt" | while read -r sample_name
do

  bam_file="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.surject.GRCh38.sorted.bam.bai"
  dup_bam="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bam"
  tmp_dir="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/tmp_for_java"
  # 检查条件：BAM dup_bam 文件不存在,tmp_dir也不存在
  if [[ -f "$bam_file" && ! -f "$dup_bam" && ! -d "$tmp_dir" ]] ; then
    sbatch <<EOF  
#!/bin/bash
#SBATCH -p kshcexclu20
#SBATCH -c 16
#SBATCH --mem=50g 
#SBATCH -J realign.$sample_name
#SBATCH -o /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.realign.log

source activate realign
cd /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name
mkdir -p tmp_for_java
gatk MarkDuplicates --java-options " -Xms35G -Xmx35G -XX:ParallelGCThreads=12 -Djava.io.tmpdir=./tmp_for_java " -I $sample_name.surject.GRCh38.sorted.bam -O $sample_name.surject.GRCh38.sorted.dedup.bam -M $sample_name.GRCh38.markdup.txt --REMOVE_DUPLICATES false --CREATE_INDEX true
cat $sample_name.surject.GRCh38.sorted.dedup.bam | bamleftalign -f /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.GRCh38.reordered.fa --compressed > $sample_name.surject.GRCh38.sorted.dedup.lefted.bam
samtools index -@ 16 $sample_name.surject.GRCh38.sorted.dedup.lefted.bam

gatk3 -Xms35G -Xmx35G -XX:ParallelGCThreads=12 -Djava.io.tmpdir=./ -T RealignerTargetCreator --remove_program_records --disable_bam_indexing -drf DuplicateRead -R /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.GRCh38.reordered.fa  -I $sample_name.surject.GRCh38.sorted.dedup.lefted.bam -o forIndelRealigner.intervals
awk -F '[:-]' 'BEGIN { OFS = "\t" } { if( $3 == "") { print $1, $2-1, $2 } else { print $1, $2-1, $3}}' forIndelRealigner.intervals > forIndelRealigner.intervals.bed
bedtools slop -i forIndelRealigner.intervals.bed -g /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.GRCh38.reordered.fa.fai -b 160 > forIndelRealigner.widened.bed

export JAVA_TOOL_OPTIONS="-Xms35G -Xmx35G -XX:ParallelGCThreads=12" 
# v2.24
abra2 --targets forIndelRealigner.widened.bed \
          --in $sample_name.surject.GRCh38.sorted.dedup.lefted.bam \
          --out $sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bam \
          --ref /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.GRCh38.reordered.fa \
          --index --log warn error \
          --threads 16 --tmpdir ./tmp_for_java
samtools index -@16 $sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bam

rm -r tmp_for_java
rm *bed
rm $sample_name.GRCh38.markdup.txt
rm forIndelRealigner.intervals
rm $sample_name.surject.GRCh38.sorted.dedup.bam
rm $sample_name.surject.GRCh38.sorted.dedup.bai
rm $sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bai
rm $sample_name.surject.GRCh38.sorted.dedup.lefted.bam*

EOF
  else
    # 打印信息以标记跳过的样本
    if [[ ! -f "$bam_file" ]]; then
      echo "BAM file for $sample_name is missing, skipping."
    elif [[ -f "$dup_bam" ]]; then
      echo "realign file for $sample_name already exists, skipping."
    fi
  fi
done



#deepvariant-------------------------------------------------
cd /Business/liangs/WGS6004/bam_vg_GRCh38/batch5
tail -n +2 "/Business/liangs/WGS6004/LC6004_batch5_bam2fastq.txt" | while read -r sample_name
do
  # 定义路径
  vcf_file="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.deepvariant.gvcf.gz"
  dup_bam="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bam.bai"
  tmp_dir="/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/dpvariant"
  # 检查条件：不存在结果vcf，存在dupbam，且dpvariant已运行结束
  if [[ ! -f "$vcf_file" && -f "$dup_bam" && ! -d "$tmp_dir" ]] ; then
    sbatch <<EOF  
#!/bin/bash
#SBATCH -p kshcexclu20
#SBATCH -c 26
#SBATCH --mem=32g 
#SBATCH -J dpvar.$sample_name
#SBATCH -o /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.deepvariant.log

mkdir -p /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/dpvariant
module load singularity/3.7.3
singularity exec -B /Business/:/Business/ /Business/liangs/software/deepvariant_pangenome_aware_deepvariant-1.8.0.sif /opt/deepvariant/bin/run_pangenome_aware_deepvariant \
  --model_type=WGS --ref=/Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.GRCh38.reordered.fa \
  --reads=/Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.surject.GRCh38.sorted.dedup.lefted.realigned.bam \
  --num_shards=4 --sample_name_reads=$sample_name \
  --output_vcf /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.deepvariant.vcf.gz \
  --output_gvcf /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/$sample_name.deepvariant.gvcf.gz \
  --pangenome /Business/liangs/database/CPC_graph/CPC_HPRC_reconstruct_GRCh38ref_T2Tplus_CN1plus.gbz --sample_name_pangenome CPC.HPRC \
  --regions chr6:20000000-40000000 \
  --disable_small_model \
  --intermediate_results_dir /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/dpvariant 

rm -r /Business/liangs/WGS6004/bam_vg_GRCh38/batch5/$sample_name/dpvariant
EOF
  else

    if [[ ! -f "$dup_bam" ]]; then
      echo "bam file for $sample_name is missing, skipping."
    elif [[ -f "$vcf_file" ]]; then
      echo "VCF file for $sample_name already exists, skipping."
    fi
  fi
done

#joint calling #27-34Mb
sbatch <<EOF  
#!/bin/bash
#SBATCH -p kshcexclu20
#SBATCH -c 32
#SBATCH --mem=100g 
#SBATCH -J jointcalling
#SBATCH -o /Business/liangs/WGS6004/jointcalling/jointcalling.log

module load singularity/3.7.3
singularity exec -B /Business/:/Business/ /Business/liangs/software/glnexus_v1.4.1.sif /usr/local/bin/glnexus_cli -m 1 -t 2 \
         --config DeepVariant_unfiltered /Business/liangs/WGS6004/bam_vg_GRCh38/batch*/*/*.deepvariant.gvcf.gz --bed /Business/liangs/WGS6004/jointcalling/HLA.bed | bcftools view - | bgzip -@ 2 -c > /Business/liangs/WGS6004/jointcalling/WGS6004.HLA.vcf.gz

EOF


