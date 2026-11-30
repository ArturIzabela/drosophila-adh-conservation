import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from prepare_sequences import select_longest_per_gene


def product(accession, length, species="Drosophila example", gene_id="1"):
    return {
        "species": species,
        "gene_id": gene_id,
        "transcript_accession": accession.replace("P_", "M_"),
        "protein_accession": accession,
        "protein_length": length,
    }


def test_selects_longest_protein_independently_for_each_gene():
    products = [
        product("XP_000001.1", 100),
        product("XP_000002.1", 120),
        product("XP_000003.1", 110),
        product("XP_000004.1", 200, species="Drosophila other", gene_id="2"),
        product("XP_000005.1", 180, species="Drosophila other", gene_id="2"),
    ]

    selected = select_longest_per_gene(products)

    assert selected[("Drosophila example", "1")]["protein_accession"] == "XP_000002.1"
    assert selected[("Drosophila other", "2")]["protein_accession"] == "XP_000004.1"


def test_equal_length_ties_use_lexicographic_protein_accession():
    products = [
        product("XP_000009.1", 256),
        product("XP_000002.1", 256),
        product("XP_000005.1", 256),
    ]

    selected = select_longest_per_gene(products)

    assert selected[("Drosophila example", "1")]["protein_accession"] == "XP_000002.1"
