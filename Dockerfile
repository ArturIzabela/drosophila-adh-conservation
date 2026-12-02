FROM condaforge/miniforge3:26.9.4-2@sha256:3a0d9b6b5d8b9059aca9b82ee7660b5f558b71fe764b94dea294549e88287bcf

COPY environment.yml /tmp/environment.yml
RUN conda env create --file /tmp/environment.yml \
    && conda clean --all --yes

WORKDIR /workspace
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "drosophila-adh-conservation"]
CMD ["python", "--version"]
