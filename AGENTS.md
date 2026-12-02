# AGENTS.md

## Project overview

This repository contains a reproducible comparative-analysis workflow for alcohol dehydrogenase (Adh) proteins in five *Drosophila* species: *D. melanogaster*, *D. simulans*, *D. sechellia*, *D. yakuba*, and *D. pseudoobscura*. The scientific question is how conserved the selected Adh protein isoforms are and where differences occur in their multiple-sequence alignment.

This is a script-based scientific workflow, not an installable Python package, web application, or long-running service. Python integrates the workflow and calculates descriptive statistics; MAFFT performs the alignment. The approved dataset has five sequences, and the checked-in alignment has 290 columns (verified).

The analysis is limited to protein sequences from an explicitly preserved NCBI ortholog set anchored at *D. melanogaster* Gene ID `3771877`. It does not perform nucleotide, codon-aware, phylogenetic, dN/dS, domain, or selection analysis. Do not describe pairwise divergence as a model-corrected evolutionary distance, or the identity heatmap as a phylogenetic tree.

`README.md` is the detailed scientific and reproducibility documentation, including acquisition commands, the complete alignment/logging command, observed results, and interpretation limits.

## Repository layout

```text
.
├── Dockerfile                         # Builds the pinned Conda execution environment
├── environment.yml                   # Conda channels and exact dependency versions
├── data/
│   ├── raw/
│   │   ├── source_manifest.json      # Acquisition provenance and SHA-256 checksums
│   │   └── ncbi_adh/                # Original NCBI ZIP, FASTA, and JSON/JSONL reports
│   └── processed/
│       ├── adh_proteins.fasta        # Five selected proteins with stable short IDs
│       └── sequence_metadata.tsv     # Species, gene, accession, length, and source metadata
├── results/
│   ├── adh_alignment.fasta           # MAFFT L-INS-i alignment
│   ├── alignment.log                 # Aligner command, version, timestamps, and diagnostics
│   ├── sequence_summary.tsv
│   ├── pairwise_identity.tsv
│   ├── pairwise_divergence.tsv
│   ├── site_conservation.tsv
│   └── figures/
│       ├── pairwise_identity.png
│       └── site_conservation.png
├── src/
│   ├── prepare_sequences.py          # NCBI report validation and representative selection
│   └── analyze_alignment.py          # Alignment validation, metrics, tables, and figures
└── tests/
    ├── test_prepare_sequences.py
    └── test_analyze_alignment.py
```

Raw data, processed data, results, and figures are tracked in Git. There is no separate build-output directory.

## Configuration and technology stack

- `environment.yml` defines the `drosophila-adh-conservation` Conda environment using `conda-forge` and `bioconda`.
- Exact pins are Python 3.15.2, Biopython 1.88, pandas 3.1.1, Matplotlib 3.11.2, pytest 9.2.0, MAFFT 7.526, and NCBI Datasets CLI 18.9.0.
- `Dockerfile` starts from `condaforge/miniforge3:26.9.4-2` pinned by its multi-architecture SHA-256 digest, creates that environment, cleans Conda caches, and sets `/workspace` as the working directory.
- The Docker `ENTRYPOINT` wraps commands with `conda run --no-capture-output -n drosophila-adh-conservation`. Its default `CMD` only prints the Python version; it does not run the pipeline.
- Biopython handles FASTA records, pandas handles metadata and TSV tables, and Matplotlib creates PNG figures. Matplotlib explicitly uses the non-interactive `Agg` backend before importing `pyplot`.
- NCBI Datasets CLI is needed only to repeat network-dependent acquisition. Preparation, alignment, analysis, and tests use preserved local inputs.
- There is no `pyproject.toml`, `setup.py`, `requirements.txt`, `package.json`, lockfile, task runner, or application server configuration. There is also no CI/CD configuration.

## Build and environment checks

Run commands from the repository root. The canonical execution environment is Docker:

```bash
docker build --tag drosophila-adh-conservation:stage2 .
```

The README's mount syntax is for Git Bash on Windows:

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python -c "import Bio, pandas, matplotlib, pytest; print('Python imports passed')"

docker run --rm drosophila-adh-conservation:stage2 mafft --version
docker run --rm drosophila-adh-conservation:stage2 datasets version
```

In WSL, use `${PWD}` instead of `$(pwd -W)` for the host side of the mount. The container's `/workspace` is the repository root, so all default relative paths resolve correctly.

## Runtime architecture and workflow

Run the stages in this order: **prepare sequences → align with MAFFT → analyze alignment → test**. The acquisition step is separate and is the only stage that requires network access.

### 1. Optional NCBI acquisition

The original NCBI package and reports under `data/raw/ncbi_adh` are immutable source inputs. `data/raw/source_manifest.json` records the source URLs, acquisition command and time, requested and observed taxa, tool version, filenames, and SHA-256 checksums.

Do not edit raw files during normal development or analysis. Reacquisition can change annotations and selected records; use the exact command in `README.md` only when intentionally updating the source dataset, and update provenance and checksums accordingly.

### 2. Representative protein selection

```bash
docker run --rm --network none -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python src/prepare_sequences.py
```

`src/prepare_sequences.py`:

- Reads `data_report.jsonl`, `product_report.jsonl`, and `protein.faa` from `data/raw/ncbi_adh`.
- Requires exactly one NCBI Gene ID per approved species and verifies membership in the NCBI Ortholog group containing reference Gene ID `3771877`.
- Links products to genes and selects the longest protein per `(species, gene_id)`.
- Breaks equal-length ties by lexicographic protein accession, then transcript accession.
- Validates metadata mappings, unique accessions, sequence presence, allowed residues, and agreement between FASTA and metadata lengths. Ambiguous residues produce warnings.
- Writes one sequence per species in the fixed order `Dmel`, `Dsim`, `Dsec`, `Dyak`, `Dpse`, plus the corresponding metadata table.

The script accepts `--raw-dir`, `--output-fasta`, and `--output-metadata`; use these arguments for isolated experiments rather than overwriting canonical outputs.

### 3. Multiple-sequence alignment

The exact aligner invocation is:

```bash
mafft --localpair --maxiterate 1000 --thread 1 --inputorder data/processed/adh_proteins.fasta
```

Run it inside the same Docker environment. Its standard output becomes `results/adh_alignment.fasta`; diagnostics and execution metadata belong in `results/alignment.log`. Use the complete Bash command in `README.md` when regenerating the canonical alignment so the log retains the command, MAFFT version, UTC timestamps, diagnostics, and exit status.

The flags select L-INS-i, set the iteration limit, reduce thread-related variability, and preserve input order. Analysis depends on that order, so do not replace `--inputorder` with sorted output without also changing validation and metadata handling.

### 4. Descriptive analysis

```bash
docker run --rm --network none -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python src/analyze_alignment.py
```

`src/analyze_alignment.py` first verifies that IDs and order match the unaligned input, all aligned lengths are equal, removing `-` exactly recovers every original sequence, metadata rows match alignment order, species names are unique, and ungapped lengths match metadata.

Metric definitions are part of the analysis contract:

- Pairwise identity is `100 * identical residues / columns with a non-gap residue in both sequences`.
- Pairwise divergence is `100 - identity`; gaps are excluded rather than counted as mismatches.
- Site occupancy is `100 * non-gap sequences / total sequences`.
- Consensus conservation is `100 * most frequent residue count / non-gap sequences`.
- Gap percentage is `100 * gap count / aligned length`.
- Consensus ties use the lexicographically smallest residue among the most frequent residues.

Undefined cases fail explicitly: unequal aligned lengths, a pair with zero comparable columns, or an all-gap alignment column. The script writes four TSV tables and two PNG figures. Figures are generated from the exported TSV files at 200 DPI. Site-profile positions are 1-based alignment columns, not *D. melanogaster* residue numbers.

The script accepts `--input-fasta`, `--alignment`, `--metadata`, and `--results-dir`. It overwrites same-named outputs in the selected results directory.

## Code organization and conventions

- Keep workflow stages in their existing scripts. Both scripts expose small, directly testable functions and use a `main()` guard with `argparse` for CLI execution.
- Use `pathlib.Path` for paths. Default paths are repository-relative and assume the repository root as the working directory.
- Use Biopython `SeqIO`, `Seq`, and `SeqRecord` for FASTA handling, pandas for tables, and standard-library collections for grouping and residue counts.
- Preserve deterministic species order, accession tie-breaking, alignment order, and six-decimal floating-point TSV output (`float_format="%.6f"`). Tables use tab separators, no row index except the two square pairwise matrices, and `\n` line terminators.
- Raise `ValueError` with specific validation messages. CLI entry points catch `OSError` and `ValueError` and exit with an `Error: ...` message.
- Create output parent directories as needed. Close Matplotlib figures after saving.
- Follow the existing plain Python style: descriptive names, short focused functions, double-quoted strings, and no unnecessary abstraction. No formatter, linter, type-checker, or coverage tool is configured; do not claim such checks are required.
- Tests import modules by inserting the root `src` directory into `sys.path`; the source tree is not a package and is not pip-installed.

## Testing instructions

Run the complete suite from the repository root:

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  pytest -p no:cacheprovider
```

The suite contains 14 tests (2 in `tests/test_prepare_sequences.py`, 12 in `tests/test_analyze_alignment.py`). Tests are offline, use synthetic records and pytest's `tmp_path`, and exercise calculation and validation functions rather than comparing full pipeline outputs. Existing coverage includes longest-protein selection and tie-breaking, alignment integrity, identity and divergence calculations, gap-aware denominators, matrix symmetry and diagonals, site occupancy and consensus conservation, gap percentages, unequal lengths, and zero-denominator errors.

When changing these functions, add focused synthetic cases with manually calculable expected values to the corresponding existing test module. Do not introduce network calls into tests. `-p no:cacheprovider` avoids creating `.pytest_cache`; Python bytecode caches are ignored by `.gitignore`.

## Deployment, reproducibility, and security considerations

- There is no application deployment process. Delivery consists of the Dockerfile, pinned environment, preserved inputs, scripts, tests, and tracked outputs. Running the analysis is a manual containerized CLI operation.
- The normal offline workflow must work after the image is built and `data/raw` is present. Preparation and analysis explicitly use `--network none`; MAFFT also needs no network.
- Only the separate NCBI acquisition command should contact external services. No credentials or secret configuration are documented or required by the repository.
- Treat raw files and their manifest as provenance, not scratch space. Do not silently replace source records or present regenerated results as based on the original dataset if acquisition changed.
- Docker bind-mounts give the container write access to the repository. Use temporary output paths when experimenting, and inspect Git diffs after running stages because canonical FASTA, TSV, PNG, and log files are overwritten.
- The README records that the full offline pipeline was reproduced from preserved raw data with byte-identical FASTA, TSV, and PNG outputs and 14 passing tests. Preserve that reproducibility when modifying selection rules, alignment flags, metric definitions, table formatting, or figure settings.
- Results describe only the selected isoforms in this five-species ortholog set. Conservation at a column does not establish function or selection, and the N-terminal occupancy pattern may reflect biology, annotation, or alignment uncertainty.
