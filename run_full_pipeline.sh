#!/bin/bash
set -euo pipefail
shopt -s nullglob

#############################################
# QC SETTINGS
#############################################
FWD_PRIMER="CCTACGGGNGGCWGCAG"
REV_PRIMER="GACTACHVGGGTATCTAATCC"
MIN_LEN=200
QUAL=20
THREADS=4

#############################################
# QIIME 2 SETTINGS
#############################################
CLASSIFIER="silva-138-99-nb-classifier.qza"
TRUNC_LEN_F=250
TRUNC_LEN_R=250
OTU_IDENTITY=0.97
SAMPLING_DEPTH=5000
ANCOM_COLUMN="condition"

#############################################
WORKDIR=$(pwd)
OUTDIR="qiime2_results"
################################################

mkdir -p preqc trimmed postqc multiqc krona lefse plots integrity ${OUTDIR}

echo "=================================================="
echo " MICROBIOME PIPELINE STARTED"
echo "=================================================="

###########################################
echo "STEP 0/18 : FILE INTEGRITY CHECK (MD5SUM)"
###########################################
docker run --rm -v $(pwd):/data 4dndcic/md5:v2 \
  sh -c "md5sum /data/fastq/*q.gz > /data/integrity/md5sum_fastq.txt"	

###########################################
echo "STEP 1/18 : FASTQ STATISTICS (SEQKIT)"
###########################################
docker run --rm -v ${WORKDIR}:/data quay.io/biocontainers/seqkit:2.8.1--h9ee0642_0 \
  sh -c "seqkit stats /data/fastq/*.fq.gz > /data/integrity/seqkit_fastq_stats.txt"

###########################################
echo "STEP 2/18 : PRE-QC (FASTQC)"
###########################################
docker run --rm -v ${WORKDIR}:/data staphb/fastqc \
  sh -c  "fastqc /data/fastq/*.fq.gz -o preqc -t ${THREADS}"

###########################################
echo "STEP 3/18 : CUTADAPT TRIMMING"
###########################################
docker run --rm \
  --entrypoint bash \
  -v $(pwd):/data \
  pegi3s/cutadapt -c '
set -e
mkdir -p /data/trimmed

for r1 in /data/fastq/*_1.fq.gz; do
  sample=$(basename "$r1" _1.fq.gz)
  r2="/data/fastq/${sample}_2.fq.gz"

  echo "▶ Trimming sample: $sample"

  cutadapt \
    -g '"${FWD_PRIMER}"' \
    -G '"${REV_PRIMER}"' \
    -q '"${QUAL}"' \
    -m '"${MIN_LEN}"' \
    -o /data/trimmed/${sample}_R1.fastq.gz \
    -p /data/trimmed/${sample}_R2.fastq.gz \
    "$r1" "$r2"
done
'
  
###########################################
echo "STEP 4/18 : POST-QC (FASTQC)"
###########################################
docker run --rm -v ${WORKDIR}:/data staphb/fastqc \
  sh -c "fastqc /data/trimmed/*.fastq.gz -o postqc -t ${THREADS}"

###########################################
echo "STEP 5/18 : MULTIQC"
###########################################
docker run --rm -v ${WORKDIR}:/data ewels/multiqc \
  sh -c "multiqc /data/preqc /data/postqc -o /data/multiqc"

#############################################
echo "STEP 6/18 : MANIFEST FILE PREPARATION"
#############################################
MANIFEST="${WORKDIR}/manifest.tsv"
echo -e "sample-id\tforward-absolute-filepath\treverse-absolute-filepath" > ${MANIFEST}

for r1 in ${WORKDIR}/trimmed/*_R1.fastq.gz; do
 sample=$(basename ${r1} _R1.fastq.gz)
 echo -e "${sample}\t/mnt/c/microbiomepipeline/trimmed/${sample}_R1.fastq.gz\t/mnt/c/microbiomepipeline/trimmed/${sample}_R2.fastq.gz" >> ${MANIFEST}
done

#################################################
echo "STEP 7–16/18 : QIIME 2 CORE PIPELINE"
#################################################
docker run --rm \
  -v ${WORKDIR}:/data \
  quay.io/qiime2/amplicon:2025.10 bash << EOF

EOF

###########################################
echo "STEP 7/18 : QIIME IMPORT"
###########################################
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path /data/manifest.tsv \
  --input-format PairedEndFastqManifestPhred33V2 \
  --output-path /data/${OUTDIR}/demux.qza

###########################################
echo "STEP 8/18 : DADA2 DENOISING"
###########################################
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs /data/${OUTDIR}/demux.qza \
  --p-trunc-len-f ${TRUNC_LEN_F} \
  --p-trunc-len-r ${TRUNC_LEN_R} \
  --p-n-threads ${THREADS} \
  --o-table /data/${OUTDIR}/asv_table.qza \
  --o-representative-sequences /data/${OUTDIR}/asv_rep_seqs.qza \
  --o-denoising-stats /data/${OUTDIR}/denoising-stats.qza

###########################################
echo "STEP 9/18 : OTU CLUSTERING (VSEARCH)"
###########################################
qiime vsearch cluster-features-de-novo \
  --i-table /data/${OUTDIR}/asv_table.qza \
  --i-sequences /data/${OUTDIR}/asv_rep_seqs.qza \
  --p-perc-identity ${OTU_IDENTITY} \
  --o-clustered-table /data/${OUTDIR}/otu_table_raw.qza \
  --o-clustered-sequences /data/${OUTDIR}/otu_rep_seqs_raw.qza

###########################################
echo "STEP 10/18 : OTU RENAMING (AUTO)"
###########################################
qiime tools export \
  --input-path /data/${OUTDIR}/otu_table_raw.qza \
  --output-path /data/${OUTDIR}/otu_export

biom convert \
  -i /data/${OUTDIR}/otu_export/feature-table.biom \
  -o /data/${OUTDIR}/otu_table.tsv \
  --to-tsv

awk 'BEGIN{print "#SampleID\tNewID"} NR>2{printf "%s\tOTU_%d\n",$1,NR-2}' \
  /data/${OUTDIR}/otu_table.tsv > /data/${OUTDIR}/feature-id-map.tsv

qiime feature-table rename-ids \
  --i-table /data/${OUTDIR}/otu_table_raw.qza \
  --m-metadata-file /data/${OUTDIR}/feature-id-map.tsv \
  --m-metadata-column NewID \
  --o-renamed-table /data/${OUTDIR}/otu_table.qza

qiime tools export \
  --input-path /data/${OUTDIR}/otu_rep_seqs_raw.qza \
  --output-path /data/${OUTDIR}/otu_repseqs_export

vsearch \
  --fastx_filter /data/${OUTDIR}/otu_repseqs_export/dna-sequences.fasta \
  --relabel OTU_ \
  --relabel_start 1 \
  --fastaout /data/${OUTDIR}/otu_rep_seqs.fasta

qiime tools import \
  --input-path /data/${OUTDIR}/otu_rep_seqs.fasta \
  --type 'FeatureData[Sequence]' \
  --output-path /data/${OUTDIR}/otu_rep_seqs.qza

###########################################
echo "STEP 10.6/18 : OTU SUMMARY STATS"
###########################################
mkdir -p /data/${OUTDIR}/otu_stats

qiime feature-table summarize \
  --i-table /data/${OUTDIR}/otu_table.qza \
  --m-metadata-file /data/metadata.tsv \
  --o-visualization /data/${OUTDIR}/otu_stats/otu_table_summary.qzv

qiime feature-table tabulate-seqs \
  --i-data /data/${OUTDIR}/otu_rep_seqs.qza \
  --o-visualization /data/${OUTDIR}/otu_stats/otu_repseqs_summary.qzv

###########################################
echo "STEP 11/18 : TAXONOMY"
###########################################
qiime feature-classifier classify-sklearn \
  --i-classifier /data/${CLASSIFIER} \
  --i-reads /data/${OUTDIR}/otu_rep_seqs.qza \
  --o-classification /data/${OUTDIR}/taxonomy.qza

###########################################
echo "STEP 12/18 : PHYLOGENETIC TREE"
###########################################
qiime phylogeny align-to-tree-mafft-fasttree \
  --i-sequences /data/${OUTDIR}/otu_rep_seqs.qza \
  --o-rooted-tree /data/${OUTDIR}/rooted-tree.qza

###########################################
echo "STEP 13/18 : DIVERSITY"
###########################################
qiime diversity core-metrics-phylogenetic \
  --i-phylogeny /data/${OUTDIR}/rooted-tree.qza \
  --i-table /data/${OUTDIR}/otu_table.qza \
  --p-sampling-depth ${SAMPLING_DEPTH} \
  --m-metadata-file /data/metadata.tsv \
  --output-dir /data/${OUTDIR}/core-metrics

###########################################
echo "STEP 14/18 : TAXONOMY HEATMAP"
###########################################
qiime taxa collapse \
  --i-table /data/${OUTDIR}/otu_table.qza \
  --i-taxonomy /data/${OUTDIR}/taxonomy.qza \
  --p-level 6 \
  --o-collapsed-table /data/${OUTDIR}/genus_table.qza

qiime feature-table heatmap \
  --i-table /data/${OUTDIR}/genus_table.qza \
  --m-metadata-file /data/metadata.tsv \
  --m-metadata-column ${ANCOM_COLUMN} \
  --o-visualization /data/${OUTDIR}/taxonomy_heatmap.qzv

###########################################
echo "STEP 15/18 : ANCOM"
###########################################
qiime composition add-pseudocount \
  --i-table /data/${OUTDIR}/otu_table.qza \
  --o-composition-table /data/${OUTDIR}/otu_comp.qza

qiime composition ancom \
  --i-table /data/${OUTDIR}/otu_comp.qza \
  --m-metadata-file /data/metadata.tsv \
  --m-metadata-column ${ANCOM_COLUMN} \
  --o-visualization /data/${OUTDIR}/ancom_${ANCOM_COLUMN}.qzv

###########################################
echo "STEP 16/18 : PICRUSt2 (ASV-BASED)"
###########################################
qiime picrust2 full-pipeline \
  --i-table /data/${OUTDIR}/asv_table.qza \
  --i-seq /data/${OUTDIR}/asv_rep_seqs.qza \
  --output-dir /data/${OUTDIR}/picrust2_asv \
  --p-threads ${THREADS}


# EXPORTS FOR KRONA + LEFSE
qiime tools export --input-path ${OUTDIR}/otu_table.qza --output-path /data/krona
qiime tools export --input-path ${OUTDIR}/genus_table.qza --output-path /data/lefse
EOF

#################################################
echo "STEP 17/18 : KRONA PLOT"
#################################################
docker run --rm -v ${WORKDIR}:/data bioconda/krona bash -c "
biom convert -i /data/krona/feature-table.biom -o /data/krona/table.tsv --to-tsv &&
awk 'NR>1{sum=0;for(i=2;i<=NF;i++)sum+=\$i;print sum\"\t\"\$1}' /data/krona/table.tsv \
> /data/krona/krona_input.txt &&
ktImportText /data/krona/krona_input.txt -o /data/krona/krona.html
"

#################################################
echo "STEP 18/18 : LEFSE ANALYSIS"
#################################################
docker run --rm -v ${WORKDIR}:/data biobakery/lefse bash -c "
biom convert -i /data/lefse/feature-table.biom -o /data/lefse/lefse_input.tsv --to-tsv &&
format_input.py /data/lefse/lefse_input.tsv /data/lefse/formatted.in -c 1 -u 1 -o 1000000 &&
run_lefse.py /data/lefse/formatted.in /data/lefse/results.res &&
plot_res.py /data/lefse/results.res /data/lefse/lda.png &&
plot_cladogram.py /data/lefse/results.res /data/lefse/cladogram.png
"

echo "=================================================="
echo " PIPELINE COMPLETED SUCCESSFULLY"
echo "=================================================="
