FROM rocker/r-ver:4.2.3

# Install system dependencies
RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libgsl0-dev \
    libudunits2-dev \
    libz-dev \
    libx11-dev \
    libxt-dev \
    build-essential \
    curl \
    wget \
    ca-certificates

# Install the required R dependency `ff`
RUN R -e "install.packages('ff', repos='https://cloud.r-project.org')"

# Now install PopGenome manually from CRAN archive
RUN wget https://cran.r-project.org/src/contrib/Archive/PopGenome/PopGenome_2.7.5.tar.gz && \
    R CMD INSTALL PopGenome_2.7.5.tar.gz && \
    rm PopGenome_2.7.5.tar.gz

# Optional: install other R packages you may need
RUN R -e "install.packages(c('ape'), repos = 'https://cloud.r-project.org')"

RUN R -e "stopifnot('PopGenome' %in% rownames(installed.packages()))"

# Set working directory
WORKDIR /home/project

# Copy your local scripts and files
COPY . /home/project

# Default command
CMD ["R"]
