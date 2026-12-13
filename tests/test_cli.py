"""Tests for the command line interface."""

from pathlib import Path

from primerchecker.cli import main

SAMPLE_DIR = Path(__file__).resolve().parent.parent / "sample_data"
TEMPLATE = str(SAMPLE_DIR / "phix174.fasta")
PRIMERS = str(SAMPLE_DIR / "primers.tsv")


def test_sample_table_reports_three_passing_pairs_and_one_failure(capsys):
    exit_code = main(["--template", TEMPLATE, "--primers", PRIMERS])
    output = capsys.readouterr().out
    assert exit_code == 1          # p4 is deliberately bad
    assert "4 pair(s) checked: 3 PASS, 0 WARN, 1 FAIL" in output
    assert "425 bp at 812-1236" in output


def test_only_good_pairs_exit_zero(tmp_path, capsys):
    table = tmp_path / "good.tsv"
    table.write_text("pair_id\tforward\treverse\n"
                     "p1\tCGTGCGTCAAAAATTACGTG\tCCATAAACGTGACGATGAGG\n")
    exit_code = main(["--template", TEMPLATE, "--primers", str(table)])
    assert exit_code == 0
    assert "1 pair(s) checked: 1 PASS" in capsys.readouterr().out


def test_missing_template_is_reported(capsys):
    exit_code = main(["--template", "/no/such.fasta", "--primers", PRIMERS])
    assert exit_code == 2
    assert "cannot read" in capsys.readouterr().err


def test_several_records_need_a_record_name(tmp_path, capsys):
    template = tmp_path / "two.fasta"
    template.write_text(">one\nACGTACGTACGTACGTACGT\n>two\nACGTACGTACGTACGTACGA\n")
    exit_code = main(["--template", str(template), "--primers", PRIMERS])
    assert exit_code == 2
    assert "--record" in capsys.readouterr().err


def test_record_name_selects_one_sequence(tmp_path, capsys):
    template = tmp_path / "two.fasta"
    template.write_text(">one\nACGTACGTACGTACGTACGT\n>two\nACGTACGTACGTACGTACGA\n")
    exit_code = main(["--template", str(template), "--primers", PRIMERS, "--record", "two"])
    output = capsys.readouterr().out
    assert exit_code in (0, 1)
    assert "two (20 bp)" in output


def test_unknown_record_name_is_reported(tmp_path, capsys):
    template = tmp_path / "two.fasta"
    template.write_text(">one\nACGTACGTACGTACGTACGT\n")
    exit_code = main(["--template", str(template), "--primers", PRIMERS, "--record", "nope"])
    assert exit_code == 2
    assert "no record named" in capsys.readouterr().err


def test_product_range_must_make_sense(capsys):
    exit_code = main(["--template", TEMPLATE, "--primers", PRIMERS,
                      "--min-product", "500", "--max-product", "400"])
    assert exit_code == 2
    assert "max-product" in capsys.readouterr().err
