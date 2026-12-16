
FROM ghcr.io/berkeley-chem-179-279/dev:latest

# Install dependencies
RUN apt-get update && apt-get install -y \
    g++ \
    libarmadillo-dev \
    python3 \
    python3-rdkit \
    && rm -rf /var/lib/apt/lists/*

# Verify RDKit installation
RUN /usr/bin/python3 -c "import rdkit; print(rdkit.__version__)"

# Set application directory
WORKDIR /app

# Copy project source code
COPY src/ /app/src/

# Copy entrypoint
COPY entrypoint.sh /app/entrypoint.sh

# Move into source directory
WORKDIR /app/src

# Compile custom MMFF94 implementation
RUN g++ -O3 -std=c++17 *.cpp \
    -larmadillo \
    -o mmff94

# Make entrypoint executable
RUN chmod +x /app/entrypoint.sh

# Set entrypoint
ENTRYPOINT ["/app/entrypoint.sh"]

