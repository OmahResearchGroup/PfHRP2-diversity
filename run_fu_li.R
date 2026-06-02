

# Build the container
docker build -t popgenome-env .

# Run the container interactively and mountworking directory
docker run -it --rm -v "$PWD":/home/project popgenome-env





# Load samples individually and run stats on each
# Dir structure
aligned_labelled/
├── Burkina_Faso/
│   └── Burkina_Faso_aligned.fasta
├── Cameroon/
│   └── Cameroon_aligned.fasta
├── Ghana/
│   └── Ghana_aligned.fasta


library(PopGenome)

# List of country folders
countries <- list.dirs(path = "Popgenome/aligned_labelled", full.names = TRUE, recursive = FALSE)

results <- list()

for (country_path in countries) {
  country_name <- basename(country_path)
  cat("Processing:", country_name, "\n")
  
  # Read the aligned FASTA file
  GENOME <- readData(country_path, format = "FASTA", include.unknown = TRUE)
  
  # Skip if no individuals found
  if (length(get.individuals(GENOME)) == 0) {
    cat(" - Skipping", country_name, ": No valid sequences.\n")
    next
  }
  
  # Set the population
  GENOME <- set.populations(GENOME, get.individuals(GENOME))
  
  # Compute neutrality statistics
  GENOME <- neutrality.stats(GENOME, detail = TRUE)
  stats <- get.neutrality(GENOME)[[1]][1, c("Tajima.D", "Fu.Li.F", "Fu.Li.D")]
  
  results[[country_name]] <- stats
}

# Combine and export
results_df <- do.call(rbind, results)
results_df <- round(results_df, 5)
write.csv(results_df, "neutrality_stats_by_country.csv", row.names = TRUE)





# calc stats from all samples 
library(PopGenome)

# Step 1: Read the aligned FASTA file
GENOME.class <- readData("Popgenome/fasta_file", format = "FASTA", include.unknown = TRUE)

GENOME.class@region.names
GENOME.class <- neutrality.stats(GENOME.class, detail = TRUE)
get.neutrality(GENOME.class)
get.neutrality(GENOME.class)[[1]]
                            Tajima.D n.segregating.sites Rozas.R_2   Fu.Li.F
HRP_with_blanklines.fasta -0.9430751                   1        NA -2.136416
                            Fu.Li.D Fu.F_S Fay.Wu.H Zeng.E Strobeck.S
HRP_with_blanklines.fasta -2.220828    NaN      NaN    NaN        NaN







# multiple samples, calculated from one alignment file
# Load the PopGenome package
library(PopGenome)

# Step 1: Read the aligned FASTA file
GENOME.class <- readData("Popgenome", format = "FASTA", include.unknown = TRUE)

GENOME.class@region.names

# Step 2: Extract individual names
individuals <- get.individuals(GENOME.class)[[1]]

# Step 3: Automatically detect countries by splitting sequence names
country_tags <- sub(".*\\|", "", individuals)

# Step 4: Group individuals by country
country_groups <- split(individuals, country_tags)

# Step 5: Assign populations
GENOME.class <- set.populations(GENOME.class, country_groups)

# Step 6: Run neutrality statistics
GENOME.class <- neutrality.stats(GENOME.class, detail = TRUE)

# Step 7: Extract the results
neutrality_list <- get.neutrality(GENOME.class)

# Step 8: Collect Tajima's D, Fu and Li's F & D into a data frame
results <- list()

for (i in seq_along(country_groups)) {
  country_name <- names(country_groups)[i]
  stats <- neutrality_list[[i]][1, c("Tajima.D", "Fu.Li.F", "Fu.Li.D")]
  results[[country_name]] <- stats
}

# Step 9: Combine results into a data frame
results_df <- do.call(rbind, results)
results_df <- round(results_df, 5)

# Step 10: Print results
print(results_df)

# Step 11: Save to CSV
write.csv(results_df, file = "neutrality_stats_by_country.csv", row.names = TRUE)


# one sample   
ghana_inds <- individuals[country_tags == "Cameroon"]
GENOME.ghana <- set.populations(GENOME.class, list(ghana_inds))
get.sum.data(GENOME.ghana)  






