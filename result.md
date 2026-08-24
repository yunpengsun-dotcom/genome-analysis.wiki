1. Genome assembly (PacBio long reads)

**Assembler:** Canu  
**Input:** PacBio long reads  
**Output:** `efm.contigs.fasta`

2. Assembly evaluation (QUAST)

| Metric                      | Value           |
|-----------------------------|-----------------|
| Number of contigs           | 9               |
| Total length (bp)           | 3,135,564       |
| Largest contig (bp)         | 2,763,566       |
| GC (%)                      | 37.79           |
| N50 (bp)                    | 2,763,566       |
| L50                         | 1               |
| N90 (bp)                    | 216,000         |
| L90                         | 2               |
| # N's per 100 kbp           | 0.00            |

 3. Structural and functional annotation (Prokka)

- **Predicted protein‑coding genes:** 3118  
- Output files: GFF, FAA, FNA, TSV (functional annotation)

4. Synteny / homology comparison with a closely related genome

**Reference genome:** *Enterococcus faecalis* CP014529.1  
**Tool:** BLASTN  
**Average nucleotide identity:** 91.59%  

**Total aligned bases per contig (from BLAST):**  
- tig00000001: 4,716,810 bp  
- tig00000002: 280,400 bp  
- tig00000003: 3,593 bp  
- tig00000004: 7,185 bp  
- tig00000005: 5,424 bp  

Most of the assembly (especially the main contig) shows extensive homology with the reference.

5. RNA‑seq read pre‑processing and quality control

5.1 Trimming
Trimmomatic was used to remove adapters and low‑quality bases (phred < 20, sliding window 4:15).  
Paired‑end reads were retained for all samples.

5.2 Quality control (FastQC)

Raw reads (summary)
- Each sample had between 23–27 million paired reads.
- GC% ranged from 42–45%.
- Base quality: Q30 > 90% (visual inspection of FastQC reports).
- Moderate adapter contamination present.

Trimmed reads (paired‑end only)
| Sample | Read end | Total sequences | GC% |
|--------|----------|----------------|-----|
| **BH** |          |                |     |
| ERR1797972 | R1 | 26,280,951 | 43 |
| ERR1797972 | R2 | 26,280,951 | 42 |
| ERR1797973 | R1 | 23,281,160 | 42 |
| ERR1797973 | R2 | 23,281,160 | 42 |
| ERR1797974 | R1 | 22,537,266 | 43 |
| ERR1797974 | R2 | 22,537,266 | 42 |
| **Serum**|          |                |     |
| ERR1797969 | R1 | 25,207,228 | 45 |
| ERR1797969 | R2 | 25,207,228 | 44 |
| ERR1797972 | R1 | 26,280,951 | 43 |
| ERR1797972 | R2 | 26,280,951 | 42 |

*Note: ERR1797970 and ERR1797971 paired trimmed files were also processed; the table shows representative samples. Full FastQC reports are available in the repository.*

- After trimming, adapter contamination was eliminated and per‑base quality improved (Q30 > 95% in all samples, as judged from the “Per base sequence quality” plots).

6. RNA‑seq read alignment against the assembled genome

**Aligners:** BWA‑MEM + SAMtools  
**Quantification:** featureCounts (Subread package)  

| Sample | Assigned reads | Total aligned reads | Assignment rate (%) |
|--------|----------------|----------------------|----------------------|
| BH_7972 | 23,996,572    | 27,540,532           | 87.1 |
| BH_7973 | 23,917,953    | 27,418,670           | 87.2 |
| BH_7974 | 21,650,636    | 24,849,674           | 87.1 |
| Serum_7969 | 16,469,166 | 26,172,315           | 62.9 |
| Serum_7970 | 18,969,590 | 29,422,980           | 64.5 |
| Serum_7971 | 17,669,115 | 28,111,999           | 62.9 |

- BH (rich medium) samples consistently showed higher assignment rates (~87%) than Serum samples (~63%), suggesting a larger transcriptomic shift in serum.

7. Differential expression analysis (DESeq2)

**Comparison:** Serum vs BH (Serum as treatment, BH as control)  
**Filtering:** keep genes with at least 10 reads in at least 3 samples  
**Threshold for significance:** |log₂ fold change| > 1 and adjusted p‑value (padj) < 0.05

| Result | Number |
|--------|--------|
| Total significant DEGs | 1336 |
| Up‑regulated in Serum | 667 |
| Down‑regulated in Serum | 670 |

**Visual outputs (available in the repository):**  
- Volcano plot  
- PCA plot  
- Heatmap of significant genes  

> PCA analysis revealed a clear separation between the Serum and BH sample groups primarily along PC1, with PC1 accounting for the total variance (100%). The Serum biological replicates clustered tightly, indicating good intra-group reproducibility. Although the BH samples were clearly distinct from the Serum samples, they showed a degree of dispersion along the PC2 axis, suggesting potentially higher biological variation within the BH group.

ACT alignment results show the genomic similarity and homology between the EFM assembly result and the reference genome. Red and blue blocks represent regions with similar sequences, while connector bands indicate corresponding regions between the two genomes. Large, continuous regions indicate high conservation, while variations in the direction or position of connector bands indicate genomic rearrangements or differences in genome organization.
8. Summary

- A high‑quality draft genome of *E. faecalis* was assembled (N50 = 2.76 Mb, 9 contigs) and annotated with 3118 protein‑coding genes.
- Homology against a reference strain was high (91.59% average identity; the main contig aligned with >4.7 Mb of the reference).
- RNA‑seq data processing (Trimmomatic + FastQC) yielded clean reads suitable for alignment, with Q30 > 95% after trimming.
- Approximately 87% of BH reads and 63% of Serum reads were successfully assigned to annotated features.
- DESeq2 identified 1336 differentially expressed genes (|log2FC|>1, padj<0.05) when comparing serum to rich medium, with roughly equal numbers of up‑ and down‑regulated genes.


