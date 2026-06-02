

# Plot tree, coloured and labelled by countries
# Load the libraries
library(ggtree)
library(treeio)
library(ggplot2)
library(dplyr)
library(tidyverse)
library(ggtreeExtra)


# Read the tree
tree <- read.tree("HRP2_aligned_cds.fasta.treefile")

# Read the metadata
metadata <- read.csv("metadata.csv")

# Create tip labels in format "SampleID (Country)"
metadata <- metadata %>%
  mutate(Label = paste0(SampleID, " (", Country, ")"))

# Replace tree tip labels
tree$tip.label <- sapply(tree$tip.label, function(x) {
  if (x %in% metadata$SampleID) {
    paste0(x, " (", metadata$Country[metadata$SampleID == x], ")")
  } else {
    x
  }
})


# Main tree plot (neutral branch color)
p <- ggtree(tree, layout = "rectangular", size = 0.6, color = "grey30")

# Attach metadata to tip data
p$data <- p$data %>%
  left_join(metadata, by = c("label" = "Label")) %>%
  mutate(
    label = ifelse(
      str_detect(label, "MD[0-9]+"),
      paste0(str_extract(label, "MD[0-9]+"), " (", str_extract(label, "(?<=\\()[^)]+"), ")"),
      label
    )
  )


# Define custom colors for each country
country_colors <- c(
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

# Define the base plot with colored tip labels 
p_final <- p +
  geom_tiplab(aes(label = label, color = Country), size = 2.3, offset = 0.05, show.legend = FALSE) +  # Hide this layer’s legend
  
  # Dummy points used ONLY for legend
  geom_point(
    data = p$data %>% filter(!is.na(Country)),
    aes(x = x, y = y, color = Country),
    shape = 16, size = 2, show.legend = TRUE
  ) +
  
  scale_color_manual(values = country_colors, name = "Country") +
  theme_tree2() +
  theme(
    legend.position =  "right",
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.margin = margin(0, 0, 0, 0),
    legend.key = element_blank()  # removes weird line box
  ) +
  labs(title = "Phylogenetic Tree Colored by Country")

# Print final plot
print(p_final)




### for tip only, sampleis + country excluded from tree label
# Remove geom_tiplab entirely - just colored points at tips
p_final <- p +
  # Colored points at the tips instead of text
  geom_point(data = p$data %>% filter(isTip), 
             aes(x = x, y = y, color = Country), 
             size = 2, show.legend = FALSE) +
  
  # Dummy points for legend
  geom_point(
    data = p$data %>% filter(!is.na(Country)),
    aes(x = x, y = y, color = Country),
    shape = 16, size = 2, show.legend = TRUE
  ) +
  
  scale_color_manual(values = country_colors, name = "Country") +
  theme_tree2() +
  theme(
    legend.position = "right",
    axis.text = element_blank(),
    axis.title = element_blank(),
    plot.margin = margin(0, 0, 0, 0),
    legend.key = element_blank()
  ) +
  labs(title = "Phylogenetic Tree Colored by Country")

print(p_final)





# plot with hap clusters, generated from hap_network_script
# Load tree and metadata
tree <- read.tree("/haplotypes.phy.treefile")
metadata <- read.csv("/metadata_clusters.csv")

# Create Country Composition Table
pie_data <- metadata %>%
  group_by(Cluster, Country) %>%
  tally() %>%
  ungroup() %>%
  mutate(Hap = paste0("Hap", Cluster))


tip_labels <- pie_data %>%
  group_by(Hap) %>%
  summarise(Countries = paste(unique(Country), collapse = ", ")) %>%
  mutate(Label = str_glue("{Hap} ({Countries})"))

label_map <- setNames(tip_labels$Label, tip_labels$Hap)

tree$tip.label <- label_map[tree$tip.label]

#plot hap tree
plot(tree, cex = 0.4)




# Use Dominant country to colour
# Color Branches and Tips by Dominant Country
# Get dominant country per cluster
dom_country <- metadata %>%
  group_by(Cluster) %>%
  count(Country) %>%
  slice_max(n, n = 1) %>%
  ungroup() %>%
  mutate(Hap = paste0("Hap", Cluster))


# Assign a color per country
country_colors <- c(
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

# Map dominant country to color per haplotype
hap_colors <- country_colors[dom_country$Country]
names(hap_colors) <- dom_country$Hap

# Ensure no NA values by filtering only tree tips present in color map
valid_tips <- tree$tip.label %in% names(hap_colors)
if (any(!valid_tips)) {
  warning("Some tip labels are missing in hap_colors. They'll be colored black.")
}
clean_haps <- sub(" .*", "", tree$tip.label) 

tip_col_vector <- hap_colors[clean_haps]
tip_col_vector[is.na(tip_col_vector)] <- "black"  # fallback color

# Edge colors: assign tip color to terminal edges
edge_colors <- rep("black", nrow(tree$edge))
for (i in seq_len(nrow(tree$edge))) {
  child <- tree$edge[i, 2]
  if (child <= length(tree$tip.label)) {
    hap <- clean_haps[child]
    edge_colors[i] <- hap_colors[hap]
    if (is.na(edge_colors[i])) edge_colors[i] <- "black"
  }
}

# Plot coloured tree
plot(tree,
     tip.color = tip_col_vector,
     edge.color = edge_colors,
     cex = 0.7,
     x.lim = 1.5 * max(node.depth.edgelength(tree)),
     label.offset = 0.002,
     show.tip.label = TRUE
)

legend("topright", legend = names(country_colors), fill = country_colors, cex = 0.7, bty = "n")





#PLOS ONE specs
tiff("/Tree_by_hap_coloured.tiff",
     width = 6, height = 4.5, units = "in",
     res = 300,
     compression = "lzw",
     family = "Arial")

par(mar = c(2, 1, 3, 1)) 

plot(tree,
     tip.color = tip_col_vector,
     edge.color = edge_colors,
     cex = 0.5,
     x.lim = 1.5 * max(node.depth.edgelength(tree)),
     label.offset = 0.0015,
     show.tip.label = TRUE,
     main = "Haplotype Tree (Colored by Dominant Country)"
)

legend("topright",
       legend = names(country_colors),
       fill = country_colors,
       cex = 0.6,
       bty = "n")

dev.off()



#check image res
library(magick)
image_info(image_read("Tree_by_hap_coloured.tiff"))



# Fix DPI metadata, dpi was showing 72x72
img_fixed <- image_read("Tree_by_hap_coloured.tiff")
image_write(img_fixed, "Tree_by_hap_coloured_fixed.tiff", density = "300x300")
image_info(image_read("Tree_by_hap_coloured_fixed.tiff"))

