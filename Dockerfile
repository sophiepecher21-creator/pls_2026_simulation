FROM continuumio/miniconda3:24.9.2-0

WORKDIR /project

ENV PYTHONHASHSEED=0
ENV OMP_NUM_THREADS=1

# Install dependencies first to enable layer caching
COPY environment.yml .
RUN conda env create -f environment.yml && conda clean --all --yes

# Copy project source and configuration
COPY src/ src/
COPY config/ config/
COPY run.py pyproject.toml README.md LICENSE ./

# Install the simulation package
RUN conda run -n pls2026 pip install --no-deps --no-build-isolation -e .

# Run the simulation
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "pls2026", "python", "run.py"]
