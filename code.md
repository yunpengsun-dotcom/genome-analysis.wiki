#Blast
cat > plot_blast_dotplot.R << 'EOF'
blast <- read.table("synteny.blast.out", sep="\t", 
                    col.names=c("qseqid","sseqid","pident","length","mismatch","gapopen",
                                "qstart","qend","sstart","send","evalue","bitscore"))

library(ggplot2)
p <- ggplot(blast, aes(x=qstart, y=sstart, color=qseqid)) +
     geom_point(alpha=0.5, size=0.8) +
     facet_wrap(~qseqid, scales="free") +
     labs(x="Query coordinate (contig)", y="Reference coordinate (CP014529_1)") +
     theme_minimal() +
     theme(legend.position="none")
ggsave("blast_dotplot.pdf", p, width=10, height=8)
cat("Dotplot saved to blast_dotplot.pdf\n")
EOF


module load R/4.5.1-gfbf-2024a
Rscript plot_blast_dotplot.R

#Deseq2
#!/bin/bash -l
#SBATCH -A uppmax2026-1-61
#SBATCH -p pelle
#SBATCH -c 2
#SBATCH --mem=8G
#SBATCH -t 01:00:00
#SBATCH -J DESeq2_analysis
#SBATCH --mail-type=ALL
#SBATCH --output=DESeq2_%j.out

module load R/4.5.1-gfbf-2024a
cd /home/sunyp/genome-analysis/11_RNAseq_alignment/alignment_results

Rscript --vanilla -e '
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(tidyr)

counts_file <- "counts_simple.txt"
countData <- read.table(counts_file, header = TRUE, row.names = 1, check.names = FALSE)
cat("Original column names:\n")
print(colnames(countData))

# 
clean_names <- gsub("^BH/|^Serum/", "", colnames(countData))
colnames(countData) <- clean_names
cat("\nCleaned column names:\n")
print(clean_names)

# 
sample_names <- colnames(countData)
condition <- ifelse(grepl("^BH_", sample_names), "BH",
             ifelse(grepl("^Serum_", sample_names), "Serum", NA))
if (any(is.na(condition))) {
  stop("Some sample names do not start with BH_ or Serum_: ",
       paste(sample_names[is.na(condition)], collapse = ", "))
}
cat("\nSample groups:\n")
print(data.frame(Sample = sample_names, Condition = condition))
#  colData
colData <- data.frame(row.names = sample_names, condition = factor(condition, levels = c("BH", "Serum")))

#
countData <- round(countData)
dds <- DESeqDataSetFromMatrix(countData, colData, design = ~ condition)

# 
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("\nGenes after filtering:", nrow(dds), "\n")

# 
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "Serum", "BH"))
res <- res[order(res$padj), ]

# 
write.csv(as.data.frame(res), "DESeq2_results_full.csv")
cat("Full results saved to DESeq2_results_full.csv\n")

# 
sig <- subset(res, padj < 0.05 & abs(log2FoldChange) > 1)
write.csv(as.data.frame(sig), "DESeq2_significant_genes.csv")
cat("Significant genes (|log2FC|>1, padj<0.05):", nrow(sig), "\n")
cat("Up-regulated:", sum(sig$log2FoldChange > 1, na.rm=TRUE), "\n")
cat("Down-regulated:", sum(sig$log2FoldChange < -1, na.rm=TRUE), "\n")

# 
pdf("MA_plot.pdf")
plotMA(res, main = "MA Plot (Serum vs BH)", ylim = c(-5,5))
dev.off()

# 
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df$sig <- ifelse(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1,
                     ifelse(res_df$log2FoldChange > 1, "Up", "Down"), "NotSig")
volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj), color = sig)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c("Up"="red","Down"="blue","NotSig"="gray")) +
    theme_minimal() + labs(title = "Volcano Plot (Serum vs BH)") +
    geom_vline(xintercept = c(-1,1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    theme(legend.title = element_blank())
ggsave("Volcano_plot.pdf", volcano, width = 8, height = 6)

# 
if (nrow(sig) > 1) {
    vsd <- vst(dds, blind = FALSE)
    mat <- assay(vsd)[rownames(sig), ]
    annotation_col <- data.frame(Condition = colData(dds)$condition)
    rownames(annotation_col) <- colnames(mat)
    pheatmap(mat, annotation_col = annotation_col, scale = "row",
             show_rownames = FALSE, main = "Significant Genes (Serum vs BH)",
             filename = "Heatmap_significant_genes.pdf", width = 10, height = 12)
} else {
    cat("No significant genes to plot heatmap.\n")
}

# PCA 
vsd <- vst(dds, blind = FALSE)
pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))
pca_plot <- ggplot(pcaData, aes(x = PC1, y = PC2, color = condition)) +
    geom_point(size = 4) +
    xlab(paste0("PC1: ", percentVar[1], "% variance")) +
    ylab(paste0("PC2: ", percentVar[2], "% variance")) +
    theme_minimal() + ggtitle("PCA of Samples (Serum vs BH)")
ggsave("PCA_plot.pdf", pca_plot, width = 6, height = 5)

cat("\nDESeq2 analysis completed successfully!\n")
cat("Output files: DESeq2_results_full.csv, DESeq2_significant_genes.csv, MA_plot.pdf, Volcano_plot.pdf, PCA_plot.pdf\n")
if (nrow(sig) > 1) cat("Heatmap_significant_genes.pdf\n")
'

#Missing code
# 
makeblastdb -in CP014529.1.fasta -dbtype nucl -out ref_db

# BLASTN
blastn -query efm.contigs.fasta -db ref_db -out synteny.blast.out -outfmt 6 -evalue 1e-5 -num_threads 4

#fastqc
module load FastQC/0.11.9
fastqc raw/*.fastq.gz -o raw_fastqc


#QUAST
module load QUAST/5.2.0
quast.py efm.contigs.fasta -o quast_results --gene-finding --rna-finding

#egg
#!/bin/bash -l
#SBATCH -A uppmax2026-1-61
#SBATCH -p pelle
#SBATCH -c 2
#SBATCH -t 14:00:00
#SBATCH -J eggNOG_annotation
#SBATCH --mail-type=ALL
#SBATCH --output=%x.%j.out

module load eggnog-mapper

echo "Job started at: $(date)"

cd /home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/canu_output/assembly/prokka_output

mkdir -p eggnog_output

# 
DATA_DIR="/home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/resources/eggnog-mapper"

#  eggNOG‑mapper
emapper.py -i efm_annotation.faa \
           -o eggnog_output/efm \
           --cpu 2 \
           --data-dir $DATA_DIR \
           --hmmer

echo "Job finished at: $(date)"

#align
#!/bin/bash -l
#SBATCH -A uppmax2026-1-61
#SBATCH -p pelle
#SBATCH -c 2
#SBATCH -t 7:00:00
#SBATCH -J RNAseq_align_count
#SBATCH --mail-type=ALL
#SBATCH --output=%x.%j.out

module load BWA/0.7.17-GCCcore-13.3.0
module load SAMtools/1.21-GCC-13.3.0
module load Subread/2.1.1-GCC-13.3.0

GENOME="/home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/canu_output/assembly/efm.contigs.fasta"
GTF="/home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/canu_output/assembly/prokka_output/efm_annotation.gff"

BH_TRIMMED="/home/sunyp/RNAseq_raw_data/RNA-Seq_BH/trimmed"
SERUM_TRIMMED="/home/sunyp/RNAseq_raw_data/RNA-Seq_Serum/trimmed"

OUT_BASE="/home/sunyp/genome-analysis/11_RNAseq_alignment/alignment_results"
mkdir -p $OUT_BASE
BH_OUT="${OUT_BASE}/BH"
SERUM_OUT="${OUT_BASE}/Serum"
mkdir -p $BH_OUT $SERUM_OUT

process_condition() {
    local TRIMMED_DIR=$1
    local OUT_DIR=$2
    local COND_TAG=$3

    echo "Processing $COND_TAG samples from $TRIMMED_DIR"

    for R1 in $TRIMMED_DIR/*_pass_1.fastq.gz; do
        [ -f "$R1" ] || continue
        ORIG_BASE=$(basename $R1 _pass_1.fastq.gz)
        NEW_BASE="${COND_TAG}_${ORIG_BASE}"
        R2="$TRIMMED_DIR/${ORIG_BASE}_pass_2.fastq.gz"

        BAM_UNSORTED="${OUT_DIR}/${NEW_BASE}.unsorted.bam"
        BAM_SORTED="${OUT_DIR}/${NEW_BASE}.bam"

        echo "Aligning $ORIG_BASE (${COND_TAG})"

        if [ -f "$R2" ]; then
            bwa mem -t 4 $GENOME $R1 $R2 | samtools view -bS - > $BAM_UNSORTED
        else
            bwa mem -t 4 $GENOME $R1 | samtools view -bS - > $BAM_UNSORTED
        fi

        samtools sort -o $BAM_SORTED $BAM_UNSORTED
        rm $BAM_UNSORTED
        samtools index $BAM_SORTED
    done
}

process_condition "$BH_TRIMMED" "$BH_OUT" "BH"
process_condition "$SERUM_TRIMMED" "$SERUM_OUT" "Serum"


echo "Running featureCounts to generate count matrix..."

ALL_BAMS=$(find $OUT_BASE -name "*.bam" | sort)
if [ -z "$ALL_BAMS" ]; then
    echo "ERROR: No BAM files found in $OUT_BASE"
    exit 1
fi

COUNT_MATRIX="${OUT_BASE}/counts.txt"

featureCounts \
    -a $GTF \
    -o $COUNT_MATRIX \
    -g ID \
    -t CDS \
    -T 4 \
    -s 0 \
    --ignoreDup \
    $ALL_BAMS

cut -f1,7- $COUNT_MATRIX | sed '1s/\t/\n/' | grep -v "^#" > ${OUT_BASE}/counts_simple.txt

echo "========================================="
echo "All done!"
echo "Count matrix: $COUNT_MATRIX"
echo "Simplified:   ${OUT_BASE}/counts_simple.txt"
echo "========================================="

#canu
#!/bin/bash -l
#SBATCH -A uppmax2026-1-61
#SBATCH -p pelle
#SBATCH -c 2
#SBATCH -t 02:30:00
#SBATCH -J pacbio_assembly
#SBATCH --mail-type=ALL
#SBATCH --output=%x.%j.out

module load SAMtools/1.22.1-GCC-13.3.0
module load canu/2.3-GCCcore-13.3.0-Java-17
module list

cd /home/sunyp/genome-analysis/1_Zhang_2017/genomics_data/PacBio

canu -p efm -d /home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/canu_output \
  genomeSize=3.0m \
  useGrid=false \
  maxThreads=2 \
  corThreads=2 \
  oeaThreads=2 \
  cnsThreads=2 \
  -pacbio-raw *.subreads.fastq.gz \
  -bamOutput=false

#efm
#!/bin/sh


#  Paths to things we run.

bin="/sw/arch/eb/software/canu/2.3-GCCcore-13.3.0-Java-17/bin"

pn=/sw/arch/eb/software/Perl/5.38.2-GCCcore-13.3.0/bin/perl
pe=`command -v $pn`
pv=`command    $pn --version | grep version`

jn=/sw/arch/eb/software/Java/17.0.15/bin/java
je=`command -v $jn`
jv=`command    $jn -showversion 2>&1 | head -n 1`

cn=/sw/arch/eb/software/canu/2.3-GCCcore-13.3.0-Java-17/bin/canu
ce=`command -v $cn`
cv=`command    $cn -version`

#  Report paths.

echo ""
echo "Found perl (from '$pn'):"
echo "  $pe"
echo "  $pv"
echo ""
echo "Found java (from '$jn'):"
echo "  $je"
echo "  $jv"
echo ""
echo "Found canu (from '$cn'):"
echo "  $ce"
echo "  $cv"
echo ""

#  Environment for any object storage.

export CANU_OBJECT_STORE_CLIENT=
export CANU_OBJECT_STORE_CLIENT_UA=
export CANU_OBJECT_STORE_CLIENT_DA=
export CANU_OBJECT_STORE_NAMESPACE=
export CANU_OBJECT_STORE_PROJECT=
/sw/arch/eb/software/canu/2.3-GCCcore-13.3.0-Java-17/bin/sqStoreCreate \
  -o ./efm.seqStore.BUILDING \
  -minlength 1000 \
  -genomesize 3000000 \
  -coverage   200 \
  -bias       0 \
  -corrected -pacbio efm.correctedReads /gorilla/home/sunyp/genome-analysis/01_DNA_asssembly_PacBio/canu_output/efm.correctedReads.fasta.gz \
&& \
mv ./efm.seqStore.BUILDING ./efm.seqStore \
&& \
exit 0

exit 1

#read_preprocessing
#!/bin/bash -l
#SBATCH -A uppmax2026-1-61
#SBATCH -p pelle
#SBATCH -c 2
#SBATCH -t 06:00:00
#SBATCH -J RNAseq_preprocessing
#SBATCH --output=RNAseq_preprocessing_%j.out

# Load modules
module load Trimmomatic
module load FastQC

# Output directory
OUTDIR=/home/sunyp/genome-analysis/10_RNAseq_preprocessing
mkdir -p $OUTDIR

# Raw data directories
SAMPLES=(RNA-Seq_BH RNA-Seq_Serum)
BASEDIR=/home/sunyp/genome-analysis/1_Zhang_2017/transcriptomics_data

# Loop through each sample folder
for SAMPLE in "${SAMPLES[@]}"; do
    RAWDIR="$BASEDIR/$SAMPLE/raw"

    for R1 in $RAWDIR/*_1.fastq.gz; do
        R2=${R1/_1.fastq.gz/_2.fastq.gz}
        BASE=$(basename $R1 _1.fastq.gz)
        echo "Processing $BASE ..."

        # Trimmomatic
        trimmomatic PE -threads 1 \
          $R1 $R2 \
          $OUTDIR/${BASE}_R1_paired.fq.gz $OUTDIR/${BASE}_R1_unpaired.fq.gz \
          $OUTDIR/${BASE}_R2_paired.fq.gz $OUTDIR/${BASE}_R2_unpaired.fq.gz \
          ILLUMINACLIP:TruSeq3-PE.fa:2:30:10 LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36

        # FastQC
        fastqc $OUTDIR/${BASE}_R1_paired.fq.gz $OUTDIR/${BASE}_R2_paired.fq.gz -o $OUTDIR
    done
done
