
library(ape)
library(pegas)
library(igraph)
library(adegenet)
library(seqinr)

# Input FASTA
input_file <- "HRP2_aligned_cds.fasta"

# Read FASTA alignment
seqs <- read.dna(input_file, format = "fasta")

# Convert DNAbin to character matrix
seqs_char <- as.matrix(as.character(seqs))

# Filter columns by gap threshold
threshold <- 0.2  # remove columns where >30% are gaps
gap_freq <- apply(seqs_char, 2, function(col) mean(col == "-"))
seqs_filtered <- seqs_char[, gap_freq <= threshold]

cat("Original sites:", ncol(seqs_char), "\n")
cat("Filtered sites:", ncol(seqs_filtered), "\n")

# Convert filtered alignment back to DNAbin for diversity calculations
seqs_filtered_dnabin <- as.DNAbin(seqs_filtered)

# Overall diversity metrics
haps <- haplotype(seqs_filtered_dnabin)
Hd <- hap.div(haps)
num_haps <- nrow(haps)
pi <- nuc.div(seqs_filtered_dnabin)

div_summary <- data.frame(
  Num_Haplotypes = num_haps,
  Haplotype_Diversity = Hd,
  Nucleotide_Diversity = pi
)

print(div_summary)

# ------------------------------------------
# Diversity by Country
# Extract country from rownames
countries <- sapply(strsplit(rownames(seqs_filtered_dnabin), "\\|"), function(x) trimws(x[2]))

# Get unique countries
unique_countries <- unique(countries)

# Prepare output list
country_diversity <- list()

for (ctry in unique_countries) {
  # Subset sequences for this country
  aln_dnabin <- seqs_filtered_dnabin[countries == ctry, , drop = FALSE] # keeps as DNAbin matrix
  
  # Compute haplotypes
  haps <- haplotype(aln_dnabin)
  hap_div <- hap.div(haps)
  pi_val <- nuc.div(aln_dnabin)
  num_haps <- nrow(haps)
  
  # Save results
  country_diversity[[ctry]] <- data.frame(
    Country = ctry,
    Num_Haplotypes = num_haps,
    Haplotype_Diversity = hap_div,
    Nucleotide_Diversity = pi_val
  )
}

# Combine all countries
country_diversity_df <- do.call(rbind, country_diversity)

# View results
print(country_diversity_df)

# Export
write.csv(country_diversity_df,
          " nucleotide_diversity_by_country.csv",
          row.names = FALSE)






