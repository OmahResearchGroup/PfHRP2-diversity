# Load libraries
library(readr)
library(dplyr)
library(pheatmap)
library(RColorBrewer)
library(tibble)

# Load motif counts CSV exported from Python 
df <- read_csv("HRP2_repeat_motif_full_counts.csv")

# Select only repeat count columns 
repeat_columns <- paste0("Type_", 1:10)
heatmap_data <- df %>%
  select(SampleID, all_of(repeat_columns)) %>%
  column_to_rownames("SampleID")  # Set SampleID as row names

# Convert to matrix
heatmap_mat <- as.matrix(heatmap_data)

# Plot heatmap with all samples
# Adjust height so all 215 samples fit
pheatmap(
  heatmap_mat,
  color = colorRampPalette(brewer.pal(9, "Blues"))(100),
  cluster_rows = FALSE,       # cluster samples
  cluster_cols = FALSE,       # cluster repeats
  show_rownames = TRUE,      # show all sample IDs
  show_colnames = TRUE,
  fontsize_row = 6,          # reduce font to fit
  fontsize_col = 10,
  border_color = "grey",
  main = "HRP2 Repeat Motif Counts per Sample",
  angle_col = 45,
  cellwidth = 20,            
  cellheight = 6
)

# Save to file
pheatmap(
  heatmap_mat,
  color = colorRampPalette(brewer.pal(9, "Blues"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  border_color = "grey",
  main = "HRP2 Repeat Motif Counts per Sample",
  angle_col = 45,
  cellwidth = 20,
  cellheight = 6,
  filename = "HRP2_repeat_motif_full_counts_R.tiff"
)



#PLOS ONE specs
tiff("HRP2_repeat_motif_full_counts_R.tiff",
     width = 6, height = 18, units = "in",
     res = 300,
     compression = "lzw",
     type = "cairo",  
     family = "Arial")

pheatmap(
  heatmap_mat,
  color = colorRampPalette(brewer.pal(9, "Blues"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  border_color = "grey",
  main = "HRP2 Repeat Motif Counts per Sample",
  angle_col = 45,
  cellwidth = 20,
  cellheight = 6
)

dev.off()



# Calculate proper dimensions for long heatmap
n_rows <- nrow(heatmap_mat)
n_cols <- ncol(heatmap_mat)

height_inches <- (n_rows * 6)/300 + 3
width_inches <- (n_cols * 20)/300 + 2.5

# Open TIFF device with cairo graphics
tiff("HRP2_repeat_motif_full_counts_R.tiff",
     width = width_inches, 
     height = height_inches, 
     units = "in",
     res = 300,
     type = "cairo",
     compression = "lzw",
     bg = "white")

# Draw the heatmap
pheatmap(
  heatmap_mat,
  color = colorRampPalette(brewer.pal(9, "Blues"))(100),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  fontsize_col = 10,
  border_color = "grey",
  main = "HRP2 Repeat Motif Counts per Sample",
  angle_col = 45,
  cellwidth = 20,
  cellheight = 6
)

dev.off()


#check image res
library(magick)
image_info(image_read("HRP2_repeat_motif_full_counts_R.tiff"))

# Fix DPI metadata, dpi was showing 72x72
img_fixed <- image_read("Tree_by_hap_coloured.tiff")
image_write(img_fixed, "Tree_by_hap_coloured_fixed.tiff", density = "300x300")
image_info(image_read("Tree_by_hap_coloured_fixed.tiff"))


