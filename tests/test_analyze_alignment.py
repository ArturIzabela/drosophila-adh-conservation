import sys
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from analyze_alignment import (
    pairwise_identity,
    pairwise_matrices,
    sequence_summary,
    site_conservation,
    validate_alignment,
)


def write_inputs(tmp_path, aligned_text):
    input_path = tmp_path / "input.fasta"
    alignment_path = tmp_path / "alignment.fasta"
    input_path.write_text(">A\nACD\n>B\nAD\n", encoding="utf-8")
    alignment_path.write_text(aligned_text, encoding="utf-8")
    return input_path, alignment_path


def test_valid_alignment_recovers_original_sequences(tmp_path):
    input_path, alignment_path = write_inputs(tmp_path, ">A\nA-CD\n>B\nA-D-\n")

    assert validate_alignment(input_path, alignment_path) == (2, 4)


def test_alignment_rejects_changed_residues(tmp_path):
    input_path, alignment_path = write_inputs(tmp_path, ">A\nA-CD\n>B\nA-E-\n")

    with pytest.raises(ValueError, match="does not recover"):
        validate_alignment(input_path, alignment_path)


def test_alignment_rejects_unequal_aligned_lengths(tmp_path):
    input_path, alignment_path = write_inputs(tmp_path, ">A\nA-CD\n>B\nA-D\n")

    with pytest.raises(ValueError, match="same number of columns"):
        validate_alignment(input_path, alignment_path)


def test_alignment_rejects_dropped_sequences(tmp_path):
    input_path, alignment_path = write_inputs(tmp_path, ">A\nACD\n")

    with pytest.raises(ValueError, match="IDs or order differ"):
        validate_alignment(input_path, alignment_path)


def record(identifier, sequence):
    return SeqRecord(Seq(sequence), id=identifier)


def test_pairwise_identity_matches_manual_calculation():
    assert pairwise_identity("ACDE", "ACTE") == 75.0


def test_pairwise_identity_excludes_columns_with_a_gap_from_denominator():
    assert pairwise_identity("AC-DE", "ATD-E") == pytest.approx(100 * 2 / 3)


def test_pairwise_matrices_are_symmetric_with_expected_diagonal():
    records = [record("A", "AC-DE"), record("B", "ATD-E")]

    identity, divergence = pairwise_matrices(records)

    assert identity.equals(identity.T)
    assert divergence.equals(divergence.T)
    assert identity.loc["A", "A"] == 100.0
    assert identity.loc["B", "B"] == 100.0
    assert identity.loc["A", "B"] == pytest.approx(100 * 2 / 3)
    assert divergence.loc["A", "B"] == pytest.approx(100 / 3)
    assert divergence.loc["A", "A"] == 0.0
    assert (identity + divergence).equals(identity * 0 + 100.0)


def test_site_conservation_and_occupancy_have_known_denominators():
    records = [record("A", "A-C"), record("B", "AGT"), record("C", "AGG")]

    sites = site_conservation(records)

    assert sites["alignment_column"].tolist() == [1, 2, 3]
    first, second, third = [sites.iloc[index] for index in range(3)]
    assert first["occupancy_percent"] == 100.0
    assert first["consensus_conservation_percent"] == 100.0
    assert second["non_gap_sequences"] == 2
    assert second["occupancy_percent"] == pytest.approx(100 * 2 / 3)
    assert second["consensus_residue"] == "G"
    assert second["consensus_conservation_percent"] == 100.0
    assert third["non_gap_sequences"] == 3
    assert third["consensus_count"] == 1
    assert third["consensus_conservation_percent"] == pytest.approx(100 / 3)


def test_sequence_summary_calculates_ungapped_length_and_gap_percentage():
    records = [record("A", "A-CD"), record("B", "A-D-")]

    summary = sequence_summary(records)

    assert summary["ungapped_length"].tolist() == [3, 2]
    assert summary["aligned_length"].tolist() == [4, 4]
    assert summary["gap_count"].tolist() == [1, 2]
    assert summary["gap_percentage"].tolist() == [25.0, 50.0]


def test_pairwise_identity_rejects_zero_comparable_columns():
    with pytest.raises(ValueError, match="zero comparable columns"):
        pairwise_identity("A---", "---A")


def test_pairwise_identity_rejects_unequal_lengths():
    with pytest.raises(ValueError, match="equal aligned lengths"):
        pairwise_identity("AA", "A")


def test_site_conservation_rejects_all_gap_column():
    with pytest.raises(ValueError, match="column 2 has zero non-gap residues"):
        site_conservation([record("A", "A-"), record("B", "B-")])
