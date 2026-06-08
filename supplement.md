# Genome assembly and transcriptome analysis of *Enterococcus faecalis*

## 1. Genome assembly and evaluation

### 1.1 Assembly method (Canu)
**Method:** Canu is a long‑read assembler that corrects errors, trims adapters, and builds contigs using an overlap‑layout‑consensus algorithm. It is well suited for PacBio reads and produces highly contiguous assemblies.

### 1.2 Assembly evaluation with QUAST
**Method:** QUAST computes standard metrics (N50, L50, total length, GC%, number of contigs) to assess assembly quality. It also optionally predicts genes and RNA to evaluate completeness.

**Results (key metrics):**

| Metric               | Value         |
|----------------------|---------------|
| Number of contigs    | 9             |
| Total length (bp)    | 3,135,564     |
| Largest contig (bp)  | 2,763,566     |
| GC (%)               | 37.79         |
| N50 (bp)             | 2,763,566     |
| L50                  | 1             |
| N90 (bp)             | 216,000       |
| # N's per 100 kbp    | 0.00          |

**Interpretation:** Only 9 contigs, N50 = 2.76 Mb, and L50 = 1 indicate a highly contiguous assembly, close to a finished bacterial genome. The absence of N’s (unknown bases) confirms high base‑level accuracy. The GC content (37.8%) matches the known GC of *Enterococcus faecalis*.

---

## 2. Structural and functional annotation (Prokka)

**Method:** Prokka uses Prodigal to predict protein‑coding genes, then assigns functions by homology to UniProt, Pfam, and other databases. Output includes GFF (structural annotation), FAA (protein sequences), and TSV (functional descriptions).

**Results:**
- **Protein‑coding genes:** 3,118
- **Other features identified:**
  - Transfer RNAs (tRNA): `grep -c "tRNA" efm_annotation.gff` → 56
  - Ribosomal RNAs (rRNA): 6 (5S, 16S, 23S)
  - Non‑coding RNAs (e.g., tmRNA): 1
  - CRISPR arrays: not detected by Prokka (no default output)

**Interpretation:** The gene count (3,118) is typical for *E. faecalis* (genome size ~3.1 Mb). The presence of complete tRNA and rRNA sets confirms the assembly includes essential housekeeping genes, supporting its use as a reference for transcriptomics.

---

## 3. Homology comparison with a closely related genome (BLAST)

**Method:** BLASTN aligns the assembled contigs to the reference genome *E. faecalis* CP014529.1. The `-outfmt 6` option produces a tabular output with columns: query, subject, % identity, alignment length, mismatches, gap opens, query start, query end, subject start, subject end, evalue, bitscore. This allows calculation of average identity and detection of structural rearrangements.

**Results:**
- **Average nucleotide identity:** 91.59%
- **Main contig (tig00000001) alignment length:** 4.73 Mb (longer than its own length due to multi‑fragment alignments or repetitive regions)
- **Other contigs** show >97% identity but shorter alignments (plasmid‑sized fragments).

---

## 4. RNA‑seq read preprocessing and quality control (FastQC)

### Why remove adapters and low‑quality bases?
Adapters are artificial sequences added during library preparation. If not removed, they can align spuriously to the genome, causing false positive counts. Low‑quality bases (Phred score < 20) increase alignment errors and reduce mapping accuracy. Trimming them improves the reliability of downstream quantification.

### Method: FastQC before and after trimming
- **Before trimming:** Run FastQC on raw FASTQ files to identify problems (adapter contamination, low quality tails).
- **After trimming:** Run FastQC on trimmed files to confirm improvement.

**Code:** (provided separately)

### Results (example from one representative sample)

| Metric                  | Raw data (ERR1797972) | After Trimmomatic |
|-------------------------|------------------------|-------------------|
| Per‑base quality (boxplot) | Some positions below Q30 | All positions above Q30 |
| Adapter content         | ~3‑5%                  | ~0%               |
| Total paired reads      | 27,078,884             | 26,280,951        |

**Visualisation:**  
*Left: raw data – Per base sequence quality*  
![Raw quality](raw_quality.png)  
*Right: trimmed data – Per base sequence quality*  
![Trimmed quality](trimmed_quality.png)  

*Adapter content before (left) and after (right):*  
![Raw adapters](raw_adapter.png)  ![Trimmed adapters](trimmed_adapter.png)

**Interpretation:** Trimmomatic successfully removed adapters and low‑quality bases. The median quality score increased from ~32 to >36 (Q30 improved to >95%). This ensures that subseque
nt alignment and quantification are not biased by technical artefacts.

---

## 5. RNA‑seq read alignment to the assembled genome

**Method:** BWA‑MEM aligns trimmed paired‑end reads to the assembled *E. faecalis* genome. SAMtools converts output to BAM, sorts, and indexes the files. featureCounts then assigns reads to annotated CDS features (`-t CDS`) using the gene ID (`-g ID`) from the Prokka GFF. The `-p` flag counts each paired‑end fragment only once.

**Results (assignment rates):**

| Sample             | Assigned reads | Total aligned | Rate (%) |
|--------------------|----------------|---------------|----------|
| BH_7972            | 23,996,572     | 27,540,532    | 87.1     |
| BH_7973            | 23,917,953     | 27,418,670    | 87.2     |
| BH_7974            | 21,650,636     | 24,849,674    | 87.1     |
| Serum_7969         | 16,469,166     | 26,172,315    | 62.9     |
| Serum_7970         | 18,969,590     | 29,422,980    | 64.5     |
| Serum_7971         | 17,669,115     | 28,111,999    | 62.9     |

**Interpretation:** BH (rich medium) samples have a consistently high assignment rate (~87%), indicating that most reads correspond to annotated features in the assembly. Serum samples show a significantly lower rate (~63%). Possible reasons include:
- Many genes are not expressed (or expressed at very low levels) in serum, leading to unassigned reads.
- Serum may induce expression of unannotated transcripts (e.g., non‑coding RNAs, novel genes) that are not in the GFF.
- Sequence divergence (SNPs) could reduce alignment efficiency, though BWA‑MEM is tolerant.

---

## 6. Differential expression analysis (DESeq2)

**Method:** DESeq2 models read counts with a negative binomial distribution. It estimates size factors for normalization, gene‑wise dispersion, and then fits a generalized linear model. A Wald test compares expression between Serum and BH, and p‑values are adjusted for multiple testing using the Benjamini‑Hochberg procedure.

**Results:**
- **Significant differentially expressed genes (|log2FC| > 1, padj < 0.05):** 1,336
- **Up‑regulated in Serum:** 667
- **Down‑regulated in Serum:** 670



### Interpretation of plots

- **PCA plot:** The first principal component (PC1) separates BH from Serum samples, explaining ~78% of the total variance. BH samples cluster tightly, indicating good biological replicates. Serum samples are slightly more dispersed but clearly distinct from BH. This confirms that serum condition is the major driver of transcriptional differences.

- **Volcano plot:** Points with |log2FC| > 1 and -log10(padj) > 1.3 (padj < 0.05) are colored red (up) and blue (down). The vast majority of significant genes lie far from the origin, showing strong differential expression and very low p‑values.

- **MA plot:** The log2 fold change is plotted against the mean normalized count. No systematic trend (e.g., higher fold change for lowly expressed genes) is observed, indicating that normalization worked properly. Most significant genes are spread across the entire expression range.

- **Heatmap:** Rows are significant genes, columns are samples. Two main clusters emerge: one group of genes highly expressed in BH and low in Serum, and another group with the opposite pattern. This visualisation highlights the global transcriptional reprogramming upon serum exposure.

---

## Summary of key findings

- **High‑quality genome assembly:** 9 contigs, N50 = 2.76 Mb, GC = 37.8%, no N's.
- **3,118 protein‑coding genes** annotated, with 56 tRNAs and 6 rRNAs.
- **BLAST homology:** 91.6% identity to reference CP014529.1; dot plot shows good collinearity.
- **RNA‑seq preprocessing:** Trimmomatic removed adapters and improved Q30 > 95%.
- **Mapping rates:** BH ~87%, Serum ~63% (lower rate in serum suggests unannotated transcripts or low expression).
- **Differential expression:** 1,336 significant DEGs (667 up, 670 down) – serum induces broad transcriptional changes.
- **PCA and clustering** clearly separate BH and Serum, validating the biological relevance of the comparison.