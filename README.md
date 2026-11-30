# Comparative Conservation of the Adh Protein Across Drosophila Species

## Scientific question

How conserved is the alcohol dehydrogenase (Adh) protein across selected Drosophila species, and where do amino-acid differences occur in their multiple-sequence alignment?

The analysis compares one representative Adh protein per species from an NCBI ortholog set anchored at *Drosophila melanogaster* NCBI Gene ID 3771877.

## Project overview

This portfolio project provides a reproducible Docker-based workflow for selecting orthologous Adh proteins, aligning them with MAFFT L-INS-i, calculating descriptive conservation metrics, and generating traceable tables and figures.

Adh participates in alcohol metabolism and is a classic gene in Drosophila molecular-evolution studies. Its small proteins are convenient for inspecting alignments, while the [duplication history of the Adh/Adhr region](https://pubmed.ncbi.nlm.nih.gov/10958851/) makes an explicitly identified ortholog set preferable to matching gene names.

Protein sequences avoid introns, UTRs, and codon-phase requirements and allow direct description of amino-acid differences. This choice excludes synonymous variation and regulatory or nucleotide-level conservation; it cannot support dN/dS or selection inference.

**Status: analysis and reproducibility review are complete.** The approved dataset contains *D. melanogaster*, *D. simulans*, *D. sechellia*, *D. yakuba*, and *D. pseudoobscura*. The validated alignment contains five sequences and 290 columns. The full offline pipeline was reproduced from the preserved raw data; all compared FASTA, TSV, and PNG files were byte-identical, and 14 tests passed.

## Tools

- **Python:** pipeline integration and descriptive analysis.
- **Biopython:** FASTA and alignment parsing.
- **pandas:** metadata and result tables.
- **MAFFT:** external multiple-sequence alignment using L-INS-i. Biopython parses sequences but does not replace the aligner.
- **Matplotlib:** pairwise-identity heatmap and site-conservation profile.
- **pytest:** tests of calculation and validation functions.
- **NCBI Datasets CLI:** acquisition of the ortholog package and its metadata; it is not required for offline preparation or analysis.

## Environment

The verified host is Windows with Docker Desktop 4.41.2 and Docker Engine 28.1.1. The environment contains Python 3.15.2, Biopython 1.88, pandas 3.1.1, Matplotlib 3.11.2, pytest 9.2.0, MAFFT 7.526, and NCBI Datasets CLI 18.9.0.

Build the image from the project root:

```bash
docker build --tag drosophila-adh-conservation:stage2 .
```

The commands below use `$(pwd -W)` to mount the project from Git Bash. In WSL, replace `$(pwd -W)` with `${PWD}`.

Check the Python imports and external tools:

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python -c "import Bio, pandas, matplotlib, pytest; print('Python imports passed')"

docker run --rm drosophila-adh-conservation:stage2 mafft --version
docker run --rm drosophila-adh-conservation:stage2 datasets version
```

## Data source and acquisition

The source is the NCBI Gene ortholog group anchored at Gene ID [3771877](https://www.ncbi.nlm.nih.gov/gene/3771877), corresponding to FlyBase [FBgn0000055](https://flybase.org/reports/FBgn0000055), retrieved with NCBI Datasets 18.9.0 on 2026-11-29 UTC. Orthology comes from the `geneGroups` field with method `NCBI Ortholog`, not from free-text protein names. The gene report confirmed exactly one Gene ID for each approved species.

The original ZIP, protein FASTA, gene report, product report, and dataset catalog are preserved under `data/raw/ncbi_adh`. `data/raw/source_manifest.json` records the acquisition time, commands, requested and observed taxa, source URLs, tool version, filenames, and SHA-256 checksums. Raw files must not be edited.

To repeat the network-dependent acquisition in Git Bash:

```bash
mkdir -p data/raw/ncbi_adh

docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  datasets download gene gene-id 3771877 \
  --ortholog 'Drosophila melanogaster,Drosophila simulans,Drosophila sechellia,Drosophila yakuba,Drosophila pseudoobscura' \
  --include protein,product-report \
  --filename data/raw/ncbi_adh/ncbi_adh.zip \
  --no-progressbar
```

Extract the original files used by the preparation script:

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python -c "from pathlib import Path; from zipfile import ZipFile; output = Path('data/raw/ncbi_adh'); names = ['protein.faa', 'data_report.jsonl', 'product_report.jsonl', 'dataset_catalog.json']; archive = ZipFile(output / 'ncbi_adh.zip'); [(output / name).write_bytes(archive.read('ncbi_dataset/data/' + name)) for name in names]; print('Extracted:', ', '.join(names))"
```

## Representative protein selection

`src/prepare_sequences.py` reads the preserved NCBI JSON Lines reports and protein FASTA. It uses `geneId`, `taxname`, `symbol`, `transcripts`, `accessionVersion`, and `protein.length` to link every protein to its species, gene, transcript, and versioned accession.

The rule selects the **longest protein per NCBI Gene ID**. Equal-length ties are resolved by lexicographic protein accession; transcript accession provides a deterministic fallback if the same protein accession occurs more than once. The rule is reproducible, but the longest isoform is not necessarily biologically equivalent across species.

The script rejects missing or ambiguous gene mappings, missing selected sequences, invalid or empty sequences, duplicate accessions, unsupported residues, and discrepancies between FASTA and metadata lengths. Ambiguous amino-acid symbols are reported if present.

Run preparation offline after the raw data are present:

```bash
docker run --rm --network none -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python src/prepare_sequences.py
```

Outputs:

- `data/processed/adh_proteins.fasta`: one protein per species with stable IDs `Dmel`, `Dsim`, `Dsec`, `Dyak`, and `Dpse`.
- `data/processed/sequence_metadata.tsv`: species, short ID, Gene ID, symbol, transcript and protein accessions, protein length, and source package.

Selected records:

| Species | Short ID | NCBI Gene ID | Protein accession | Length |
|---|---|---:|---|---:|
| *Drosophila melanogaster* | Dmel | 3771877 | NP_001027266.1 | 256 aa |
| *Drosophila simulans* | Dsim | 6732347 | XP_016024999.1 | 256 aa |
| *Drosophila sechellia* | Dsec | 6611292 | XP_002035839.1 | 256 aa |
| *Drosophila yakuba* | Dyak | 6528253 | XP_002089306.1 | 256 aa |
| *Drosophila pseudoobscura* | Dpse | 4818070 | XP_001357375.2 | 290 aa |

## Multiple-sequence alignment

MAFFT 7.526 aligns the selected proteins using **L-INS-i**, which combines local pairwise-alignment information with iterative refinement and is suitable for a small set of protein sequences. `--maxiterate 1000` sets the maximum number of refinement iterations, `--thread 1` reduces execution variability, and `--inputorder` preserves the input sequence order.

The following command regenerates `results/adh_alignment.fasta` and preserves the command, version, timestamps, diagnostics, and exit status in `results/alignment.log`:

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 bash -lc '
alignment_command="mafft --localpair --maxiterate 1000 --thread 1 --inputorder data/processed/adh_proteins.fasta"
{
    printf "Command: %s\n" "$alignment_command"
    printf "MAFFT version: "
    mafft --version 2>&1
    printf "Started UTC: %s\n" "$(date -u +"%Y-%m-%dT%H:%M:%SZ")"
} > results/alignment.log
status=0
$alignment_command > results/adh_alignment.fasta 2> results/alignment_diagnostics.tmp || status=$?
cat results/alignment_diagnostics.tmp >> results/alignment.log
rm -f results/alignment_diagnostics.tmp
printf "Finished UTC: %s\n" "$(date -u +"%Y-%m-%dT%H:%M:%SZ")" >> results/alignment.log
printf "Execution status: exit code %s\n" "$status" >> results/alignment.log
if [ "$status" -ne 0 ]; then
    cat results/alignment.log
    exit "$status"
fi
echo "MAFFT alignment completed successfully"
'
```

## Descriptive alignment metrics

The analysis command first validates unique IDs, input order, equal aligned lengths, and exact recovery of every original sequence after removing `-` characters. It then calculates descriptive metrics using these definitions:

- A **pairwise comparable column** has a non-gap residue in both sequences.
- **Pairwise identity (%)** = `100 × identical_residues / comparable_columns`.
- **Pairwise divergence (%)** = `100 − pairwise_identity`.
- **Site occupancy (%)** = `100 × non_gap_sequences / total_sequences`.
- **Site consensus conservation (%)** = `100 × most_frequent_residue_count / non_gap_sequences`.
- **Aligned gap percentage** = `100 × gap_count / aligned_length`.

Gaps are not amino acids and are not counted as mismatches. Identity measures exact residue matches, not biochemical similarity. Pairwise divergence is an alignment-based p-distance; it is not a model-corrected evolutionary distance, divergence time, or evolutionary rate.

Run the validation and analysis offline:

```bash
docker run --rm --network none -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  python src/analyze_alignment.py
```

Outputs in `results`:

- `sequence_summary.tsv`: ungapped length, aligned length, gap count, and gap percentage per sequence.
- `pairwise_identity.tsv`: symmetric percentage matrix with full species names and 100% on the diagonal.
- `pairwise_divergence.tsv`: `100 − identity` for every pair.
- `site_conservation.tsv`: one row per 1-based alignment column, including consensus residue, numerator and denominator counts, occupancy, and consensus conservation.

The command fails clearly for unequal aligned lengths, a pair with zero comparable columns, or a column with zero non-gap residues instead of emitting undefined values.

## Results and biological interpretation

### Observations

The results describe the **selected protein isoforms**, not every transcript or the complete Adh locus.

- The analysis contains five species and 290 alignment columns.
- Among distinct species pairs, pairwise identity ranges from **90.625000% to 100.000000%**. The highest value occurs between *D. simulans* and *D. sechellia*; the lowest occurs for *D. simulans–D. pseudoobscura* and *D. sechellia–D. pseudoobscura*.
- Alignment columns 3–36 form a 34-column block with 20% occupancy. The other 256 columns are fully occupied.
- Among fully occupied columns, consensus conservation ranges from 60% to 100%; 229 of these 256 columns have 100% consensus conservation. Lower-conservation positions occur at dispersed points in the profile rather than being inferred as a functional region.

The figures are generated directly from the exported TSV files at fixed 200 DPI:

![Pairwise Adh protein identity heatmap](results/figures/pairwise_identity.png)

![Consensus conservation and occupancy across alignment columns](results/figures/site_conservation.png)

The site-profile x-axis contains **alignment-column positions**, not residue numbers in the *D. melanogaster* reference protein. The heatmap is a pairwise summary, not a phylogenetic tree.

### Interpretation

Within this small sample and the selected NCBI ortholog set, the representative Adh proteins show high exact-sequence identity, with many fully conserved alignment columns. The identical selected sequences for *D. simulans* and *D. sechellia* are an observation about these accessions; they do not imply that the species or their complete loci are identical.

The N-terminal low-occupancy block and dispersed variable columns may reflect biological sequence variation, annotation differences, or alignment uncertainty. This analysis cannot distinguish those explanations. Conservation or variation at a column does not by itself establish function, adaptation, positive selection, purifying selection, or functional divergence.

### Limitations and non-conclusions

- The sample is small and covers one gene, so it does not represent all Drosophila species, genes, or regulatory conservation.
- Ortholog membership depends on the preserved NCBI ortholog set and its annotations.
- The longest-isoform rule is deterministic but may select biologically non-equivalent isoforms and can affect lengths and gap patterns.
- Annotation quality and alignment uncertainty can affect both the N-terminal extension and apparent variable regions; aligned columns are hypotheses of residue correspondence.
- Pairwise metrics exclude columns with a gap in either member of the pair, while site occupancy reports gaps separately. Different gap treatments can change results.
- Divergence is an uncorrected alignment-based p-distance, not a model-corrected distance, divergence time, or evolutionary rate.
- No nucleotide, codon-aware, dN/dS, phylogenetic, domain, or selection analysis was performed. The heatmap does not establish ancestry or phylogenetic relationships.

## Tests

The current tests use synthetic records to verify protein selection, alignment integrity, manually calculable identity, gap-aware denominators, matrix symmetry and diagonals, site occupancy and consensus conservation, per-sequence gap percentages, and errors for unequal lengths or zero valid denominators. They do not make network calls.

```bash
docker run --rm -v "$(pwd -W):/workspace" drosophila-adh-conservation:stage2 \
  pytest -p no:cacheprovider
```

## Offline reproduction

After building the image and preserving `data/raw`, run the documented commands in this order: **Representative protein selection → Multiple-sequence alignment → Descriptive alignment metrics → Tests**. These steps do not download data. The analysis command regenerates all four TSV tables and both PNG figures; acquisition is a separate, explicitly network-dependent step.

## Project structure

```text
.
├── Dockerfile
├── environment.yml
├── data/
│   ├── raw/
│   │   ├── source_manifest.json
│   │   └── ncbi_adh/
│   │       ├── ncbi_adh.zip
│   │       ├── protein.faa
│   │       ├── data_report.jsonl
│   │       ├── product_report.jsonl
│   │       └── dataset_catalog.json
│   └── processed/
│       ├── adh_proteins.fasta
│       └── sequence_metadata.tsv
├── results/
│   ├── adh_alignment.fasta
│   ├── alignment.log
│   ├── sequence_summary.tsv
│   ├── pairwise_identity.tsv
│   ├── pairwise_divergence.tsv
│   ├── site_conservation.tsv
│   └── figures/
│       ├── pairwise_identity.png
│       └── site_conservation.png
├── src/
│   ├── prepare_sequences.py
│   └── analyze_alignment.py
└── tests/
    ├── test_prepare_sequences.py
    └── test_analyze_alignment.py
```

## Documentation

- [NCBI Datasets ortholog workflow](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/tutorials/download-ortholog-dataset/)
- [NCBI Datasets one-isoform workflow](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/tutorials/ortholog-get-one-isoform/)
- [MAFFT manual](https://mafft.cbrc.jp/alignment/software/manual/manual.html)
