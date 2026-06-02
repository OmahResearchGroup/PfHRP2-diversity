
library(ape)
library(pegas)
library(adegenet)
library(reshape2)
library(pheatmap)
library(hierfstat)


# Load aligned sequences
seqs <- read.dna("HRP2_aligned_cds_ref_removed.fasta", format = "fasta")

# Extract country directly from rownames in sequences
header_parts <- strsplit(rownames(seqs), "\\|")
seq_ids <- trimws(sapply(header_parts, `[`, 1))
countries <- trimws(sapply(header_parts, `[`, 2))

# Update rownames to be clean sample IDs 
# rownames(seqs) <- seq_ids

# Convert to genind and assign country as population
gen <- DNAbin2genind(seqs)
pop(gen) <- as.factor(countries)

# Convert genind to hierfstat format
gen_hierf <- genind2hierfstat(gen)

# Compute pairwise FST
pairwise_fst <- pairwise.WCfst(gen_hierf)

# Clean matrix # Replace NA with 0 on the diagonal
pairwise_fst[is.na(pairwise_fst)] <- 0                     
pairwise_fst[pairwise_fst < 0] <- 0   

# Round and inspect
round(pairwise_fst, 4)
# Heatmap
p <- pheatmap(pairwise_fst,
         display_numbers = TRUE,
         cluster_rows = TRUE, 
         cluster_cols = TRUE,
         treeheight_row = 0,    
         treeheight_col = 0,
         fontsize_number = 5,
         color = colorRampPalette(c("#FFE5E5", "#FF0000"))(100),
         main = "HRP2 Pairwise FST Between Countries")
p
write.csv(round(pairwise_fst, 5), file = "FST_matrix.csv")


# #PLOS ONE specs
library(pheatmap)

# Export to PLOS-compliant TIFF
tiff("fst_heatmap.tiff",
     width = 6, height = 4.5, units = "in",   # ~2100x1500 px at 300 dpi
     res = 300,
     compression = "lzw",
     family = "Arial")

# Create the heatmap
p <- pheatmap(pairwise_fst,
              display_numbers = TRUE,
              cluster_rows = TRUE, 
              cluster_cols = TRUE,
              treeheight_row = 0,    
              treeheight_col = 0,
              fontsize_number = 5,
              color = colorRampPalette(c("#FFE5E5", "#FF0000"))(100),
              main = "HRP2 Pairwise FST Between Countries")

dev.off()


#check image res
library(magick)
image_info(image_read("fst_heatmap.tiff"))



# Fix DPI metadata, dpi was showing 72x72
img_fixed <- image_read("fst_heatmap.tiff")
image_write(img_fixed, "fst_heatmap_fixed.tiff", density = "300x300")
image_info(image_read("fst_heatmap_fixed.tiff"))









