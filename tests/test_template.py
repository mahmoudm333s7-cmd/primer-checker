"""Tests for finding primer binding sites and products."""

from Bio.Seq import reverse_complement

from primerchecker.template import find_amplicons, find_sites

FORWARD = "ACGTACGTACGTACGTACGT"
REVERSE = "TTGGCCAATTGGCCAATTGG"
TEMPLATE = "G" * 30 + FORWARD + "A" * 100 + reverse_complement(REVERSE) + "C" * 30


def test_forward_primer_site_is_found_once():
    assert find_sites(TEMPLATE, FORWARD) == [(31, 50)]


def test_n_in_a_primer_matches_any_base():
    with_n = FORWARD[:19] + "N"
    assert find_sites(TEMPLATE, with_n) == [(31, 50)]


def test_reverse_primer_is_found_through_its_reverse_complement():
    # The reverse primer itself does not appear on the plus strand.
    assert find_sites(TEMPLATE, REVERSE) == []
    assert find_sites(TEMPLATE, reverse_complement(REVERSE)) == [(151, 170)]


def test_amplicon_size_and_position():
    amplicons = find_amplicons(TEMPLATE, FORWARD, REVERSE)
    assert len(amplicons) == 1
    assert (amplicons[0].start, amplicons[0].end) == (31, 170)
    assert amplicons[0].size == 140


def test_primers_in_the_wrong_order_make_no_product():
    assert find_amplicons(TEMPLATE, REVERSE, FORWARD) == []


def test_max_product_filters_long_products():
    assert find_amplicons(TEMPLATE, FORWARD, REVERSE, max_product=100) == []


def test_min_product_filters_short_products():
    assert find_amplicons(TEMPLATE, FORWARD, REVERSE, min_product=200) == []


def test_a_repeated_binding_site_makes_the_product_ambiguous():
    doubled = TEMPLATE + "A" * 10 + FORWARD
    amplicons = find_amplicons(doubled, FORWARD, REVERSE)
    assert amplicons
    assert amplicons[0].forward_sites == 2
    assert amplicons[0].ambiguous



def test_overlapping_binding_sites_are_all_counted():
    template = "AT" * 40
    primer = "ATATATATAT"
    sites = find_sites(template, primer)
    assert len(sites) == 36
    assert sites[0] == (1, 10)
    assert sites[-1] == (71, 80)


def test_overlapping_repeats_make_amplicon_ambiguous():
    forward = "ATATATATAT"
    reverse = "GGGGCCCCAA"
    template = "AT" * 40 + "A" * 20 + reverse_complement(reverse)
    amplicons = find_amplicons(template, forward, reverse)
    assert len(amplicons) == 36
    assert all(amplicon.ambiguous for amplicon in amplicons)
    assert all(amplicon.forward_sites == 36 for amplicon in amplicons)
