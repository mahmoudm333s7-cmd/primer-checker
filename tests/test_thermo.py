"""Tests for melting temperatures, hairpins and dimers."""

import pytest

from primerchecker import thermo


def test_melting_temperature_of_a_gc_rich_primer_is_higher():
    gc_rich = "GCGCGCGCGCGCGCGCGCGC"
    at_rich = "ATATATATATATATATATAT"
    assert thermo.melting_temperature(gc_rich) > thermo.melting_temperature(at_rich)


def test_longer_primer_melts_higher():
    short = "CTGATGGTTATCGCTGCTTC"
    longer = short + "ACGT"
    assert thermo.melting_temperature(longer) > thermo.melting_temperature(short)


def test_more_salt_raises_the_melting_temperature():
    primer = "CTGATGGTTATCGCTGCTTC"
    low_salt = thermo.melting_temperature(primer, **thermo.conditions(na_mm=20))
    high_salt = thermo.melting_temperature(primer, **thermo.conditions(na_mm=100))
    assert high_salt > low_salt


def test_melting_temperature_rejects_ambiguous_bases():
    with pytest.raises(thermo.ThermoError, match="only A, C, G and T"):
        thermo.melting_temperature("ACGTNACGT")


def test_perfect_duplex_is_very_stable():
    forward = "CTGATGGTTATCGCTGCTTC"
    reverse = "GAAGCAGCGATAACCATCAG"   # the reverse complement of forward
    duplex = thermo.heterodimer(forward, reverse)
    assert duplex.length == 20
    assert duplex.free_energy < -20.0
    assert duplex.involves_3_prime


def test_unrelated_primers_barely_pair():
    duplex = thermo.heterodimer("CTGATGGTTATCGCTGCTTC", "CGTTTACGGCGTAATACGAC")
    assert duplex.free_energy > -6.0


def test_free_energy_gets_more_negative_with_a_longer_duplex():
    short = thermo.duplex_free_energy("GCGCGC")
    long = thermo.duplex_free_energy("GCGCGCGCGCGC")
    assert long < short


def test_hairpin_is_found_when_the_ends_are_complementary():
    hairpin = thermo.hairpin("GGGGAAAACCCC")
    assert hairpin.found
    assert hairpin.length == 4
    assert hairpin.involves_3_prime


def test_longer_hairpin_stem_is_more_stable():
    short = thermo.hairpin("GGGGAAAACCCC")
    long = thermo.hairpin("GGGGGGAAAACCCCCC")
    assert long.free_energy < short.free_energy


def test_no_hairpin_in_a_sequence_without_complementary_ends():
    hairpin = thermo.hairpin("AAAAAAAAAAAAAAAAAAAA")
    assert not hairpin.found


def test_palindromic_primer_forms_a_homodimer():
    dimer = thermo.homodimer("ATGCAT")
    assert dimer.length == 6
    assert dimer.free_energy < -3.0


def test_random_primer_homodimer_is_weaker_than_a_palindrome():
    random_dimer = thermo.homodimer("CTGATGGTTATCGCTGCTTC")
    palindrome_dimer = thermo.homodimer("ATGCATGCATGCATGCATGCA")
    assert random_dimer.free_energy > palindrome_dimer.free_energy


def test_duplex_start_and_end_are_positions_in_the_first_primer():
    forward = "CTGATGGTTATCGCTGCTTC"
    reverse = "GAAGCAGCGATAACCATCAG"
    duplex = thermo.heterodimer(forward, reverse)
    assert (duplex.start, duplex.end) == (0, 20)
