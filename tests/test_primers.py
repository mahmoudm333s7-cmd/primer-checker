"""Tests for the Primer object and the primer table reader."""

import pytest

from primerchecker.primers import (
    Primer,
    PrimerError,
    parse_primer_table,
    read_primer_table,
)


def test_length_and_gc_percent():
    primer = Primer("p", "ACGTACGTAC")
    assert primer.length == 10
    assert primer.gc_percent == pytest.approx(50.0)


def test_lower_case_and_spaces_are_cleaned_up():
    primer = Primer("p", " acgt acgt ")
    assert primer.sequence == "ACGTACGT"


def test_rna_uracil_is_read_as_thymine():
    primer = Primer("p", "ACGUACGU")
    assert primer.sequence == "ACGTACGT"


def test_last_bases():
    primer = Primer("p", "ACGTACGTAC")
    assert primer.last_bases(3) == "TAC"


def test_empty_primer_is_rejected():
    with pytest.raises(PrimerError, match="empty"):
        Primer("p", "   ")


def test_non_dna_letters_are_rejected():
    with pytest.raises(PrimerError, match="not DNA"):
        Primer("p", "ACGTZ")


def test_parse_table_skips_header_and_comments():
    text = "# a comment\npair_id\tforward\treverse\np1\tACGT\tTTTT\n"
    pairs = parse_primer_table(text)
    assert len(pairs) == 1
    assert pairs[0].name == "p1"
    assert pairs[0].forward.sequence == "ACGT"
    assert pairs[0].reverse.sequence == "TTTT"


def test_parse_table_needs_three_columns():
    with pytest.raises(PrimerError, match="3 tab separated columns"):
        parse_primer_table("p1\tACGT\n")


def test_parse_table_needs_at_least_one_pair():
    with pytest.raises(PrimerError, match="no primer pairs"):
        parse_primer_table("pair_id\tforward\treverse\n")


def test_read_primer_table_from_disk(tmp_path):
    path = tmp_path / "primers.tsv"
    path.write_text("pair_id\tforward\treverse\np1\tACGTACGT\tTTTTGGGG\n")
    pairs = read_primer_table(path)
    assert pairs[0].name == "p1"


def test_read_primer_table_reports_missing_file(tmp_path):
    with pytest.raises(PrimerError, match="cannot read"):
        read_primer_table(tmp_path / "missing.tsv")
