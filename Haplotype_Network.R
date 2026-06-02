

# Load libraries
library(ape)
library(pegas)
library(igraph)
library(Biostrings)
library(dplyr)
library(RColorBrewer)
library(plotrix)

# STEP 1: Load and clean sequences
seqs <- read.dna("HRP2_aligned_cds.fasta", format = "fasta")
metadata <- read.csv("metadata.csv")
rownames(seqs) <- gsub(" .*", "", rownames(seqs))  # Clean headers
seqs_str <- DNAStringSet(apply(as.character(seqs), 1, paste0, collapse = ""))
names(seqs_str) <- rownames(seqs)

# STEP 2: Pairwise distance and adjacency
dist_mat <- dist.dna(seqs, model = "raw", pairwise.deletion = TRUE)
threshold <- 0.029
adj <- as.matrix(dist_mat) <= threshold
diag(adj) <- 0
g_raw <- graph_from_adjacency_matrix(adj, mode = "undirected")

# STEP 3: Clustering
clusters <- igraph::components(g_raw)$membership
names(clusters) <- names(seqs_str)
seqs_by_cluster <- split(names(clusters), clusters)

# STEP 4: Build consensus per cluster
consensus_seqs <- lapply(seqs_by_cluster, function(ids) consensusString(seqs_str[ids], ambiguityMap = "N"))
haplotypes <- DNAStringSet(unlist(consensus_seqs))
names(haplotypes) <- paste0("Hap", names(seqs_by_cluster))
# writeXStringSet(haplotypes, filepath = "haplotype_consensus.fasta")

# STEP 5: Convert for PopART (.phy export)
haplo_aln <- as.DNAbin(do.call(rbind, strsplit(as.character(haplotypes), "")))
rownames(haplo_aln) <- names(haplotypes)
# write.dna(haplo_aln, file = "haplotypes.phy", format = "sequential", nbcol = -1, colsep = "")

# create a metadata_cluster table
cluster_df <- data.frame(
  SampleID = names(clusters),
  Cluster = clusters,
  stringsAsFactors = FALSE
)

meta_clustered <- merge(metadata, cluster_df, by = "SampleID")
# write.csv(meta_clustered, "metadata_clusters.csv", row.names = FALSE)


# STEP 6: Graph of haplotypes (distance between consensuses)
dist_matrix <- dist.dna(haplo_aln, model = "raw")
threshold <- 0.05
adj_mat <- as.matrix(dist_matrix) <= threshold
diag(adj_mat) <- 0

g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected")
V(g)$name <- names(haplotypes)  # Ensure vertex names are correct

# STEP 7: Metadata
metadata$Cluster <- clusters[metadata$SampleID]
metadata_clean <- na.omit(metadata[, c("SampleID", "Country", "Cluster")])
metadata_clean$Cluster <- as.character(metadata_clean$Cluster)

# STEP 8: Country proportions per haplotype
pie_data <- metadata_clean %>%
  group_by(Cluster, Country) %>%
  tally() %>%
  ungroup()
pie_data$HapName <- paste0("Hap", pie_data$Cluster)
hap_country_counts <- split(pie_data, pie_data$HapName)



# STEP 9: Colors
all_countries <- sort(unique(pie_data$Country))

colors <- c(
  "Burkina_faso" = "#1b9e77",
  "Cameroon" = "#d95f02",
  "Drc" = "#7570b3",
  "Ghana" = "#66a61e",
  "Kenya" = "#a6761d",
  "Liberia" = "#666666",
  "Madagascar" = "#1f78b4",
  "Malawi" = "#b2df8a",
  "Nigeria" = "#fdbf6f",
  "Sierra_leone" = "#6a3d9a",
  "Sudan" = "#CDC8B1",
  "Tanzania" = "#b15928",
  "Uganda" = "#8dd3c7",
  "Zambia" = "red"
)


# STEP 10: Node sizes (frequency)
cluster_sizes <- sapply(seqs_by_cluster, length)
names(cluster_sizes) <- paste0("Hap", names(seqs_by_cluster))
V(g)$size <- sqrt(cluster_sizes[V(g)$name]) * 3  


# Define a Function to Resolve Overlaps
resolve_overlaps <- function(coords, radii, max_iter = 100, tol = 1e-4, step = 0.01) {
  for (iter in 1:max_iter) {
    moved <- FALSE
    for (i in 1:(nrow(coords) - 1)) {
      for (j in (i + 1):nrow(coords)) {
        dx <- coords[i, 1] - coords[j, 1]
        dy <- coords[i, 2] - coords[j, 2]
        dist <- sqrt(dx^2 + dy^2)
        min_dist <- radii[i] + radii[j] + 0.02  # 0.02: padding
        
        if (dist < min_dist && dist > 0) {
          
          force <- (min_dist - dist) / dist * step
          fx <- dx * force
          fy <- dy * force
          
          coords[i, 1] <- coords[i, 1] + fx
          coords[i, 2] <- coords[i, 2] + fy
          coords[j, 1] <- coords[j, 1] - fx
          coords[j, 2] <- coords[j, 2] - fy
          
          moved <- TRUE
        }
      }
    }
    if (!moved) break
  }
  coords
}


# Initial layout
layout_coords <- layout_with_fr(g)

# Compute radius per node
node_radii <- sapply(V(g)$name, function(hap) {
  0.04 + sqrt(cluster_sizes[hap]) / 20
})

# Adjust layout to reduce overlaps
layout_coords <- resolve_overlaps(layout_coords, node_radii)

#png("haplotype_network1.png",  width = 2000, height = 2000, res = 300)

par(mar = c(1, 1, 3, 1))       # Margins: bottom, left, top, right
par(pty = "s")  

plot(NA, xlim = range(layout_coords[,1]), ylim = range(layout_coords[,2]),
     type = "n", xlab = "", ylab = "", axes = FALSE,
     main = "Haplotype Network (Pie = Country, Size = Frequency)")

# Draw edges
edges <- as_edgelist(g)
for (i in 1:nrow(edges)) {
  ends <- layout_coords[match(edges[i, ], V(g)$name), ]
  segments(ends[1,1], ends[1,2], ends[2,1], ends[2,2], col = "grey")
}

# Draw pies with adjusted layout
for (i in seq_along(V(g))) {
  hap <- V(g)$name[i]
  center <- layout_coords[i, ]
  radius <- node_radii[i]
  
  if (hap %in% names(hap_country_counts)) {
    counts <- hap_country_counts[[hap]]
    slices <- counts$n
    slice_colors <- colors[counts$Country]
    floating.pie(xpos = center[1], ypos = center[2], x = slices, col = slice_colors, radius = radius)
  } else {
    floating.pie(center[1], center[2], x = 1, col = "gray", radius = radius)
  }
}

# Add haplotype labels
for (i in seq_along(V(g))) {
  center <- layout_coords[i, ]
  hap <- V(g)$name[i]
  
  text(x = center[1],
       y = center[2] + node_radii[i] + 0.007,
       labels = hap,
       cex = 0.5,
       col = "black",
       font = 2)
}

legend("topright", legend = names(colors), fill = colors, cex = 0.8, border = NA, bty = "n")
#dev.off()



# histogram
hist(as.vector(dist_mat), breaks = 100)
abline(v = 0.029, col = "red", lwd = 2)




#PLOS ONE specs
# Initial layout
layout_coords <- layout_with_fr(g)

# Compute radius per node
node_radii <- sapply(V(g)$name, function(hap) {
  0.04 + sqrt(cluster_sizes[hap]) / 20
})

# Adjust layout to reduce overlaps
layout_coords <- resolve_overlaps(layout_coords, node_radii)

tiff("haplotype_network_superfixed.tiff",
     width = 6, height = 4.5, units = "in",
     res = 300,
     compression = "lzw",
     family = "Arial")

par(mar = c(1, 1, 3, 1))
par(pty = "s")

plot(NA, xlim = range(layout_coords[,1]), ylim = range(layout_coords[,2]),
     type = "n", xlab = "", ylab = "", axes = FALSE,
     main = "Haplotype Network (Pie = Country, Size = Frequency)")

# Draw edges
edges <- as_edgelist(g)
for (i in 1:nrow(edges)) {
  ends <- layout_coords[match(edges[i, ], V(g)$name), ]
  segments(ends[1,1], ends[1,2], ends[2,1], ends[2,2], col = "grey")
}

# Draw pies
for (i in seq_along(V(g))) {
  hap <- V(g)$name[i]
  center <- layout_coords[i, ]
  radius <- node_radii[i]
  
  if (hap %in% names(hap_country_counts)) {
    counts <- hap_country_counts[[hap]]
    slices <- counts$n
    slice_colors <- colors[counts$Country]
    floating.pie(xpos = center[1], ypos = center[2],
                 x = slices, col = slice_colors, radius = radius)
  } else {
    floating.pie(center[1], center[2],
                 x = 1, col = "gray", radius = radius)
  }
}

# Add haplotype labels
for (i in seq_along(V(g))) {
  center <- layout_coords[i, ]
  hap <- V(g)$name[i]
  
  text(x = center[1],
       y = center[2] + node_radii[i] + 0.007,
       labels = hap,
       cex = 0.3,
       col = "black",
       font = 2)
}

legend("topright", legend = names(colors),
       fill = colors, cex = 0.6, border = NA, bty = "n")

dev.off()




#check image res
library(magick)
image_info(image_read("haplotype_network.tiff"))



# Fix DPI metadata, dpi was showing 72x72
img_fixed <- image_read("haplotype_network_superfixed.tiff")
image_write(img_fixed, "haplotype_network.tiff", density = "300x300")
