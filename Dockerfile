# ----------------------------------------------------------
# Base image: official Miniconda
# ----------------------------------------------------------
FROM continuumio/miniconda3:24.1.2-0

# ----------------------------------------------------------
# Avoid interactive prompts
# ----------------------------------------------------------
ENV DEBIAN_FRONTEND=noninteractive

# ----------------------------------------------------------
# Install Mamba for faster environment creation
# ----------------------------------------------------------
RUN conda install -y mamba=1.5.8 -c conda-forge

# ----------------------------------------------------------
# Copy environment.yml into container
# ----------------------------------------------------------
COPY environment.yml /tmp/environment.yml

# ----------------------------------------------------------
# Create Conda environment with Bioconda
# ----------------------------------------------------------
RUN mamba env create -f /tmp/environment.yml

# ----------------------------------------------------------
# Add Conda environment to PATH
# ----------------------------------------------------------
ENV PATH="/opt/conda/envs/spatial/bin:$PATH"

# ----------------------------------------------------------
# Activate environment for all RUN / CMD
# ----------------------------------------------------------
SHELL ["conda", "run", "-n", "spatial", "/bin/bash", "-c"]

# ----------------------------------------------------------
# Set working directory
# ----------------------------------------------------------
WORKDIR /app

# ----------------------------------------------------------
# Copy project files
# ----------------------------------------------------------
COPY . /app

# ----------------------------------------------------------
# Default command: run STAR-based spatial pipeline
# ----------------------------------------------------------
ENTRYPOINT ["conda", "run", "-n", "spatial", "python", "star_pipeline.py"]
