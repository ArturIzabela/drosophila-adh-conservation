import argparse
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from Bio import SeqIO


def read_unique_sequences(path):
    records = list(SeqIO.parse(path, "fasta"))
    if not records:
        raise ValueError(f"No sequences found in {path}")
    identifiers = [record.id for record in records]
    duplicates = sorted({identifier for identifier in identifiers if identifiers.count(identifier) > 1})
    if duplicates:
        raise ValueError(f"Duplicate sequence IDs in {path}: {duplicates}")
    return records


def validate_aligned_records(records):
    if not records:
        raise ValueError("Alignment contains no sequences")
    identifiers = [record.id for record in records]
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("Alignment contains duplicate sequence IDs")
    aligned_lengths = {len(record.seq) for record in records}
    if len(aligned_lengths) != 1:
        raise ValueError(f"Aligned sequences do not have the same number of columns: {sorted(aligned_lengths)}")
    return aligned_lengths.pop()


def validate_alignment(input_fasta, alignment_fasta):
    originals = read_unique_sequences(input_fasta)
    aligned = read_unique_sequences(alignment_fasta)
    original_ids = [record.id for record in originals]
    aligned_ids = [record.id for record in aligned]
    if aligned_ids != original_ids:
        missing = sorted(set(original_ids) - set(aligned_ids))
        unexpected = sorted(set(aligned_ids) - set(original_ids))
        raise ValueError(
            "Alignment IDs or order differ from the input; "
            f"missing={missing}, unexpected={unexpected}, input_order={original_ids}, aligned_order={aligned_ids}"
        )

    alignment_length = validate_aligned_records(aligned)
    for original, aligned_record in zip(originals, aligned, strict=True):
        if str(aligned_record.seq).replace("-", "") != str(original.seq):
            raise ValueError(f"Removing gaps does not recover the input sequence for {original.id}")
    return len(originals), alignment_length


def pairwise_identity(first_sequence, second_sequence):
    first_sequence = str(first_sequence)
    second_sequence = str(second_sequence)
    if len(first_sequence) != len(second_sequence):
        raise ValueError("Pairwise identity requires sequences with equal aligned lengths")
    comparable_columns = 0
    identical_residues = 0
    for first_residue, second_residue in zip(first_sequence, second_sequence, strict=True):
        if first_residue == "-" or second_residue == "-":
            continue
        comparable_columns += 1
        if first_residue == second_residue:
            identical_residues += 1
    if comparable_columns == 0:
        raise ValueError("Pairwise identity is undefined for a pair with zero comparable columns")
    return 100 * identical_residues / comparable_columns


def pairwise_matrices(records):
    validate_aligned_records(records)
    identifiers = [record.id for record in records]
    identity = pd.DataFrame(0.0, index=identifiers, columns=identifiers)
    for first_record in records:
        for second_record in records:
            identity.loc[first_record.id, second_record.id] = pairwise_identity(
                first_record.seq, second_record.seq
            )
    identity.index.name = "short_id"
    divergence = 100.0 - identity
    return identity, divergence


def site_conservation(records):
    alignment_length = validate_aligned_records(records)
    rows = []
    total_sequences = len(records)
    for column_index in range(alignment_length):
        residues = [
            str(record.seq)[column_index]
            for record in records
            if str(record.seq)[column_index] != "-"
        ]
        if not residues:
            raise ValueError(f"Alignment column {column_index + 1} has zero non-gap residues")
        residue_counts = Counter(residues)
        consensus_count = max(residue_counts.values())
        consensus_residue = min(
            residue for residue, count in residue_counts.items() if count == consensus_count
        )
        non_gap_sequences = len(residues)
        rows.append(
            {
                "alignment_column": column_index + 1,
                "consensus_residue": consensus_residue,
                "consensus_count": consensus_count,
                "non_gap_sequences": non_gap_sequences,
                "total_sequences": total_sequences,
                "occupancy_percent": 100 * non_gap_sequences / total_sequences,
                "consensus_conservation_percent": 100 * consensus_count / non_gap_sequences,
            }
        )
    return pd.DataFrame(rows)


def sequence_summary(records):
    alignment_length = validate_aligned_records(records)
    rows = []
    for record in records:
        sequence = str(record.seq)
        ungapped_length = len(sequence.replace("-", ""))
        gap_count = sequence.count("-")
        rows.append(
            {
                "short_id": record.id,
                "ungapped_length": ungapped_length,
                "aligned_length": alignment_length,
                "gap_count": gap_count,
                "gap_percentage": 100 * gap_count / alignment_length,
            }
        )
    return pd.DataFrame(rows)


def create_identity_heatmap(identity, output_path):
    labels = identity.index.tolist()
    if identity.columns.tolist() != labels:
        raise ValueError("Identity heatmap requires matching row and column ordering")
    figure, axis = plt.subplots(figsize=(10, 8))
    image = axis.imshow(identity.to_numpy(dtype=float), cmap="viridis", vmin=90, vmax=100)
    axis.set_xticks(range(len(labels)), labels=labels, rotation=35, ha="right", fontsize=10)
    axis.set_yticks(range(len(labels)), labels=labels, fontsize=10)
    for tick_label in [*axis.get_xticklabels(), *axis.get_yticklabels()]:
        tick_label.set_fontstyle("italic")
    for row_index in range(len(labels)):
        for column_index in range(len(labels)):
            value = float(identity.iloc[row_index, column_index])
            axis.text(
                column_index,
                row_index,
                f"{value:.6f}",
                ha="center",
                va="center",
                fontsize=9,
                color="white" if value < 95 else "black",
            )
    axis.set_title("Pairwise Adh protein identity", fontsize=15)
    axis.set_xlabel("Species")
    axis.set_ylabel("Species")
    colorbar = figure.colorbar(image, ax=axis, fraction=0.046, pad=0.04)
    colorbar.set_label("Pairwise identity (%)")
    figure.tight_layout()
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(figure)


def create_site_conservation_figure(conservation, output_path):
    columns = conservation["alignment_column"].tolist()
    if not columns or columns != list(range(1, len(columns) + 1)):
        raise ValueError("Conservation figure requires one consecutive 1-based row per alignment column")
    figure, (conservation_axis, occupancy_axis) = plt.subplots(
        2,
        1,
        figsize=(12, 7),
        sharex=True,
        gridspec_kw={"height_ratios": [2, 1]},
    )
    conservation_axis.plot(
        columns,
        conservation["consensus_conservation_percent"],
        color="#2166ac",
        linewidth=1.0,
    )
    conservation_axis.set_title("Adh protein conservation across alignment columns", fontsize=15)
    conservation_axis.set_ylabel("Consensus conservation (%)")
    conservation_axis.set_ylim(0, 101)
    conservation_axis.grid(alpha=0.25)
    occupancy_axis.plot(columns, conservation["occupancy_percent"], color="#b2182b", linewidth=1.0)
    occupancy_axis.set_ylabel("Occupancy (%)")
    occupancy_axis.set_xlabel("Alignment column (not reference-protein residue number)")
    occupancy_axis.set_ylim(0, 101)
    occupancy_axis.set_xlim(1, len(columns))
    occupancy_axis.grid(alpha=0.25)
    figure.tight_layout()
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(figure)


def run_analysis(input_fasta, alignment_fasta, metadata_path, results_dir):
    sequence_count, alignment_length = validate_alignment(input_fasta, alignment_fasta)
    records = read_unique_sequences(alignment_fasta)
    metadata = pd.read_csv(metadata_path, sep="\t")
    required_columns = {"short_id", "species", "protein_length"}
    missing_columns = sorted(required_columns - set(metadata.columns))
    if missing_columns:
        raise ValueError(f"Sequence metadata is missing columns: {missing_columns}")
    identifiers = [record.id for record in records]
    if metadata["short_id"].tolist() != identifiers:
        raise ValueError("Metadata IDs or order differ from the alignment")
    if metadata["species"].isna().any() or metadata["species"].nunique() != sequence_count:
        raise ValueError("Metadata must contain one unique species name per aligned sequence")

    summary = sequence_summary(records)
    if summary["ungapped_length"].tolist() != metadata["protein_length"].tolist():
        raise ValueError("Ungapped alignment lengths do not match sequence metadata")
    summary.insert(1, "species", metadata["species"])
    identity, divergence = pairwise_matrices(records)
    species_by_id = dict(zip(metadata["short_id"], metadata["species"], strict=True))
    identity = identity.rename(index=species_by_id, columns=species_by_id).rename_axis("species")
    divergence = divergence.rename(index=species_by_id, columns=species_by_id).rename_axis("species")
    conservation = site_conservation(records)

    results_dir = Path(results_dir)
    results_dir.mkdir(parents=True, exist_ok=True)
    outputs = {
        "sequence_summary.tsv": (summary, False),
        "pairwise_identity.tsv": (identity, True),
        "pairwise_divergence.tsv": (divergence, True),
        "site_conservation.tsv": (conservation, False),
    }
    for filename, (table, include_index) in outputs.items():
        table.to_csv(
            results_dir / filename,
            sep="\t",
            index=include_index,
            float_format="%.6f",
            lineterminator="\n",
        )
    identity_table = pd.read_csv(results_dir / "pairwise_identity.tsv", sep="\t", index_col=0)
    conservation_table = pd.read_csv(results_dir / "site_conservation.tsv", sep="\t")
    create_identity_heatmap(identity_table, results_dir / "figures" / "pairwise_identity.png")
    create_site_conservation_figure(conservation_table, results_dir / "figures" / "site_conservation.png")
    return sequence_count, alignment_length


def parse_args():
    parser = argparse.ArgumentParser(description="Calculate descriptive conservation metrics from a protein alignment.")
    parser.add_argument("--input-fasta", type=Path, default=Path("data/processed/adh_proteins.fasta"))
    parser.add_argument("--alignment", type=Path, default=Path("results/adh_alignment.fasta"))
    parser.add_argument("--metadata", type=Path, default=Path("data/processed/sequence_metadata.tsv"))
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def main():
    args = parse_args()
    try:
        sequence_count, alignment_length = run_analysis(
            args.input_fasta, args.alignment, args.metadata, args.results_dir
        )
    except (OSError, ValueError) as error:
        raise SystemExit(f"Error: {error}") from error
    print(f"Analyzed {sequence_count} sequences and {alignment_length} alignment columns")
    print(f"Wrote descriptive tables and figures to {args.results_dir}")


if __name__ == "__main__":
    main()
