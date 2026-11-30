import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

REFERENCE_GENE_ID = "3771877"
SPECIES_IDS = {
    "Drosophila melanogaster": "Dmel",
    "Drosophila simulans": "Dsim",
    "Drosophila sechellia": "Dsec",
    "Drosophila yakuba": "Dyak",
    "Drosophila pseudoobscura": "Dpse",
}
VALID_RESIDUES = frozenset("ACDEFGHIKLMNPQRSTVWYBXZJUO")
AMBIGUOUS_RESIDUES = frozenset("BXZJ")
METADATA_COLUMNS = [
    "species",
    "short_id",
    "gene_id",
    "gene_symbol",
    "transcript_accession",
    "protein_accession",
    "protein_length",
    "source_package",
]


def read_jsonl(path):
    records = []
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError as error:
                raise ValueError(f"Invalid JSON in {path} at line {line_number}: {error.msg}") from error
    if not records:
        raise ValueError(f"No records found in {path}")
    return records


def validate_gene_records(records):
    genes_by_species = defaultdict(set)
    gene_info = {}
    for record in records:
        species = record.get("taxname")
        gene_id = record.get("geneId")
        symbol = record.get("symbol")
        if not species or not gene_id or not symbol:
            raise ValueError("Gene report contains missing species, Gene ID, or symbol metadata")
        if species not in SPECIES_IDS:
            raise ValueError(f"Unexpected species in gene report: {species}")
        ortholog_groups = {
            group.get("id")
            for group in record.get("geneGroups", [])
            if group.get("method") == "NCBI Ortholog"
        }
        if REFERENCE_GENE_ID not in ortholog_groups:
            raise ValueError(f"Gene {gene_id} is not linked to NCBI ortholog group {REFERENCE_GENE_ID}")
        gene_id = str(gene_id)
        genes_by_species[species].add(gene_id)
        gene_info[(species, gene_id)] = {"gene_id": gene_id, "gene_symbol": symbol}

    missing = set(SPECIES_IDS) - set(genes_by_species)
    if missing:
        raise ValueError(f"Missing expected species in gene report: {sorted(missing)}")
    for species, gene_ids in genes_by_species.items():
        if len(gene_ids) != 1:
            raise ValueError(f"Expected exactly one Gene ID for {species}, found {sorted(gene_ids)}")
    return gene_info


def flatten_product_records(records):
    products = []
    for record in records:
        for transcript in record.get("transcripts", []):
            protein = transcript.get("protein")
            if not protein:
                continue
            products.append(
                {
                    "species": record.get("taxname"),
                    "gene_id": str(record.get("geneId") or ""),
                    "transcript_accession": transcript.get("accessionVersion") or "",
                    "protein_accession": protein.get("accessionVersion") or "",
                    "protein_length": protein.get("length"),
                }
            )
    if not products:
        raise ValueError("No protein products found in product report")
    return products


def select_longest_per_gene(products):
    grouped = defaultdict(list)
    for product in products:
        species = product.get("species")
        gene_id = str(product.get("gene_id") or "")
        accession = product.get("protein_accession")
        length = product.get("protein_length")
        if not species or not gene_id or not accession:
            raise ValueError("Product report contains missing species, Gene ID, or protein accession")
        if not isinstance(length, int) or length <= 0:
            raise ValueError(f"Invalid protein length for {accession}: {length}")
        grouped[(species, gene_id)].append(product)

    selected = {}
    for key, candidates in grouped.items():
        selected[key] = min(
            candidates,
            key=lambda product: (
                -product["protein_length"],
                product["protein_accession"],
                product["transcript_accession"],
            ),
        )
    return selected


def read_protein_records(path):
    records = {}
    for record in SeqIO.parse(path, "fasta"):
        if record.id in records:
            raise ValueError(f"Duplicate protein accession in FASTA: {record.id}")
        records[record.id] = record
    if not records:
        raise ValueError(f"No protein sequences found in {path}")
    return records


def validated_sequence(record, expected_length):
    sequence = str(record.seq).upper()
    if not sequence:
        raise ValueError(f"Empty protein sequence: {record.id}")
    unsupported = sorted(set(sequence) - VALID_RESIDUES)
    if unsupported:
        raise ValueError(f"Unsupported residues in {record.id}: {unsupported}")
    if len(sequence) != expected_length:
        raise ValueError(
            f"Length mismatch for {record.id}: FASTA has {len(sequence)}, metadata has {expected_length}"
        )
    ambiguous = sorted(set(sequence) & AMBIGUOUS_RESIDUES)
    if ambiguous:
        print(f"Warning: {record.id} contains ambiguous residues: {ambiguous}", file=sys.stderr)
    return sequence


def prepare_sequences(raw_dir, output_fasta, output_metadata):
    raw_dir = Path(raw_dir)
    output_fasta = Path(output_fasta)
    output_metadata = Path(output_metadata)
    gene_info = validate_gene_records(read_jsonl(raw_dir / "data_report.jsonl"))
    products = flatten_product_records(read_jsonl(raw_dir / "product_report.jsonl"))
    selected = select_longest_per_gene(products)
    expected_pairs = set(gene_info)
    if set(selected) != expected_pairs:
        missing = sorted(expected_pairs - set(selected))
        unexpected = sorted(set(selected) - expected_pairs)
        raise ValueError(f"Product/gene metadata mismatch; missing={missing}, unexpected={unexpected}")

    proteins = read_protein_records(raw_dir / "protein.faa")
    source_package = (raw_dir / "ncbi_adh.zip").as_posix()
    output_records = []
    rows = []
    selected_accessions = set()
    for species, short_id in SPECIES_IDS.items():
        gene_id = next(key[1] for key in expected_pairs if key[0] == species)
        product = selected[(species, gene_id)]
        accession = product["protein_accession"]
        if accession in selected_accessions:
            raise ValueError(f"Duplicate selected protein accession: {accession}")
        selected_accessions.add(accession)
        if accession not in proteins:
            raise ValueError(f"Selected protein accession is absent from FASTA: {accession}")
        sequence = validated_sequence(proteins[accession], product["protein_length"])
        output_records.append(SeqRecord(Seq(sequence), id=short_id, description=""))
        rows.append(
            {
                "species": species,
                "short_id": short_id,
                "gene_id": gene_id,
                "gene_symbol": gene_info[(species, gene_id)]["gene_symbol"],
                "transcript_accession": product["transcript_accession"],
                "protein_accession": accession,
                "protein_length": len(sequence),
                "source_package": source_package,
            }
        )

    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    output_metadata.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(output_records, output_fasta, "fasta")
    pd.DataFrame(rows, columns=METADATA_COLUMNS).to_csv(
        output_metadata, sep="\t", index=False, lineterminator="\n"
    )
    for row in rows:
        print(
            f"{row['short_id']}\t{row['species']}\t{row['gene_id']}\t"
            f"{row['protein_accession']}\t{row['protein_length']} aa"
        )


def parse_args():
    parser = argparse.ArgumentParser(description="Select one representative Adh protein per approved species.")
    parser.add_argument("--raw-dir", type=Path, default=Path("data/raw/ncbi_adh"))
    parser.add_argument("--output-fasta", type=Path, default=Path("data/processed/adh_proteins.fasta"))
    parser.add_argument(
        "--output-metadata", type=Path, default=Path("data/processed/sequence_metadata.tsv")
    )
    return parser.parse_args()


def main():
    args = parse_args()
    try:
        prepare_sequences(args.raw_dir, args.output_fasta, args.output_metadata)
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}") from error


if __name__ == "__main__":
    main()
