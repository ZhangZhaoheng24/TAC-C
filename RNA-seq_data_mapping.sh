## For wheat, maize, rice and sorghum RNA-seq data

# Quality control
cutadapt -j 4 -q 20 -m 30 -o SampleName.qc.R1.fq.gz -p SampleName.qc.R2.fq.gz SampleName_R1.fq.gz SampleName_R2.fq.gz

# Adapter removal
trimmomatic PE -threads 4 -phred33 SampleName.qc.R1.fq.gz SampleName.qc.R2.fq.gz SampleName.R1.clean.fq.gz SampleName.R1.unpaired.fq.gz SampleName.R2.clean.fq.gz SampleName.R2.unpaired.fq.gz ILLUMINACLIP:adapters.fa:2:30:10 MINLEN:30

# Mapping
STAR --genomeDir STAR_index --runThreadN 4 --readFilesIn SampleName.R1.clean.fq.gz SampleName.R2.clean.fq.gz --readFilesCommand zcat --outSAMtype BAM SortedByCoordinate --quantMode TranscriptomeSAM GeneCounts --outFileNamePrefix SampleName.

# Count using using RSEM (v1.3.0)
rsem-calculate-expression --paired-end --alignments -p 4 SampleName.Aligned.toTranscriptome.out.bam RSEM_index/reference SampleName


## For SPL7&16 and ZM7698 RNA-seq data
#quality control
fastp -i SampleName_R1.fq.gz -I SampleName_R2.fq.gz -o clean.SampleName_R1.fq.gz -O clean.SampleName_R2.fq.gz --detect_adapter_for_pe -w 4 --compression 9 -h SampleName.html -j SampleName.json

#mapping using hisat2
hisat2 -x cs.hisat -p 4 -1 SampleName.R1.clean.fq.gz -2 SampleName.R2.clean.fq.gz -S SampleName.sam
samtools view -@ 4 -bS SampleName.sam | samtools sort -@ 4 - -o SampleName.sorted.bam


#count using featureCount
featureCounts -T 4 -t exon -p -P -B -C -g gene_id -a IWGSC.gtf -o SampleName.feacount.txt SampleName.sorted.bam
