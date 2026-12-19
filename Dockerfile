FROM rocker/tidyverse:4.3.1

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends build-essential cmake python3-pip libssl-dev libbz2-dev libsdl1.2-dev liblzma-dev libcurl4-openssl-dev zlib1g-dev libxml2-dev libfontconfig1-dev libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev libtiff5-dev libjpeg-dev trf bwa bcftools samtools default-jre pandoc jq parallel && rm -rf /var/lib/apt/lists/*

# Python dependencies
RUN pip install numpy==1.25.2 cutadapt==4.4 pandas==2.0.3 bio==1.5.9 

# R configuration
# Pin CRAN to the Bioconductor 3.17 window (R 4.3 / jammy). Current CRAN pulls
# an RcppParallel that needs cmake and does not match this R release.
RUN mkdir -p /usr/local/lib/R/etc/ /usr/lib/R/etc/
RUN printf "%s\n" \
  "options(repos = c(CRAN = 'https://p3m.dev/cran/__linux__/jammy/2023-10-25'), download.file.method = 'libcurl', Ncpus = 4)" \
  "options(HTTPUserAgent = sprintf('R/%s R (%s)', getRversion(), paste(getRversion(), R.version[['platform']], R.version[['arch']], R.version[['os']])))" \
  | tee /usr/local/lib/R/etc/Rprofile.site | tee /usr/lib/R/etc/Rprofile.site
RUN R -e 'install.packages("remotes")'

# R packages
RUN Rscript -e 'install.packages("remotes", version = "2.4.2")'
RUN Rscript -e 'remotes::install_cran(c("ggbeeswarm", "gridExtra", "rmarkdown", "foreach", "doMC", "argparse"), upgrade = "never", version = c("0.6.1", "2.3", "2.17", "1.5.2", "1.3.8", "2.1.6"))'

# Bioconductor packages
RUN Rscript -e 'if (!require("BiocManager", quietly = TRUE)) { install.packages("BiocManager"); }; BiocManager::install(version = "3.17", ask = FALSE);'
RUN Rscript -e 'BiocManager::install("dada2", version = "3.17", ask = FALSE, update = FALSE); if (!requireNamespace("dada2", quietly = TRUE)) quit(status = 1)'
RUN Rscript -e 'BiocManager::install("muscle", version = "3.17", ask = FALSE)'
RUN Rscript -e 'BiocManager::install("BSgenome", version = "3.17", ask = FALSE)'
RUN Rscript -e 'pkgs <- c("dada2", "muscle", "BSgenome"); missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]; if (length(missing)) { message("Missing R packages: ", paste(missing, collapse = ", ")); quit(status = 1) }'

# Add scripts
COPY bin/ /opt/mad4hatter/bin/
RUN chmod +x /opt/mad4hatter/bin/*
ENV PATH="/opt/mad4hatter/bin:${PATH}"

# Add panel information
COPY panel_information/ /opt/mad4hatter/panel_information/
COPY conf/terra_panel.json /opt/mad4hatter/conf/terra_panel.json