# Establish the base Python environment
FROM python:3.11-slim

# Establish the working directory
WORKDIR /app

# Copy the Python dependency file
COPY nsclc_environment.txt .

# Install the required Python packages
RUN pip install --no-cache-dir -r nsclc_environment.txt

# Copy the analysis scripts
COPY scripts/ scripts/

# Establish the directories for processed data and results
RUN mkdir -p data/processed results
