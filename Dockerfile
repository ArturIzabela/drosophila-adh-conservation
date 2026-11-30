FROM condaforge/miniforge3:latest

COPY environment.yml /tmp/environment.yml
RUN conda env create --file /tmp/environment.yml \
    && conda clean --all --yes

WORKDIR /workspace
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "drosophila-adh-conservation"]
CMD ["python", "--version"]
