
library(Seurat)

# original: mapped with original fastq files
# bamtofastq: bam files back convertrd to fastq with bamtofastq function from 10X. them mapped with these fastq.
# skimmed: fastq R2 file was reduced in size by renaming reads to @read1, @read2, ... and so on and by setting quality row to a constant 'IIIIII...': 15gb --> 3gb

# skimming with this function: /Users/chris/Documents/R_packages/igsc/inst/extdata/compress_fastq/fastq_compression.bash

# skimming with relabel_fastq: 15 gb --> 3 gb
# skimming with compress_fastq_sequences w/o --triplets: 15 gb --> 2 gb
# compress_fastq_sequences

skimmed <- Seurat::Read10X_h5("/Volumes/CMS_SSD_2TB/R_scRNAseq/2019_SLE_LN/data/Sequencing_data/2026_CR9/GEX/Pat4_rep1_blood_skimmed/outs/filtered_feature_bc_matrix.h5")
bamtofastq <- Seurat::Read10X_h5("/Volumes/CMS_SSD_2TB/R_scRNAseq/2019_SLE_LN/data/Sequencing_data/2026_CR9/GEX/Pat4_rep1_blood_bamtofastq/outs/filtered_feature_bc_matrix.h5")
original <- Seurat::Read10X_h5("/Volumes/CMS_SSD_2TB/R_scRNAseq/2019_SLE_LN/data/Sequencing_data/2026_CR9/GEX/Pat4_rep1_blood/outs/filtered_feature_bc_matrix.h5")


comp1 <- scexpr::compare_UMI_matrices(skimmed, bamtofastq)
comp2 <- scexpr::compare_UMI_matrices(original, bamtofastq)
