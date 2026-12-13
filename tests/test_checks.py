"""Tests for the pass / warn / fail rules."""

from primerchecker import thermo
from primerchecker.checks import (
    FAIL,
    PASS,
    WARN,
    Rules,
    check_amplicon,
    check_cross_dimer,
    check_gc_clamp,
    check_gc_content,
    check_hairpin,
    check_length,
    check_self_dimer,
    evaluate_pair,
    worst,
)
from primerchecker.primers import Primer, PrimerPair
from primerchecker.template import Amplicon

GOOD_FORWARD = "CGTGCGTCAAAAATTACGTG"
GOOD_REVERSE = "CCATAAACGTGACGATGAGG"
POOR_FORWARD = "TTAACACTTTCGGATA"
POOR_REVERSE = "ACAGCATCGGACTCAGATAG"


def status_of(report, name):
    return next(check.status for check in report.checks if check.name == name)


def test_worst_picks_the_most_serious_status():
    assert worst([PASS, WARN]) == WARN
    assert worst([PASS, WARN, FAIL]) == FAIL
    assert worst([PASS, PASS]) == PASS


def test_length_boundaries():
    rules = Rules()
    forward = Primer("f", "ACGTACGTACGTACGTACGT")        # 20 nt
    short = Primer("r", "ACGTACGTACGTACGTA")             # 17 nt
    tiny = Primer("r", "ACGTACGTACGT")                   # 12 nt
    assert check_length(forward, forward, rules).status == PASS
    assert check_length(forward, short, rules).status == WARN
    assert check_length(forward, tiny, rules).status == FAIL


def test_gc_content_boundaries():
    rules = Rules()
    balanced = Primer("f", "ACGTACGTACGTACGTACGT")        # 50% GC
    low = Primer("f", "AAATAAATAAATAAATAAAT")            # 5% GC
    assert check_gc_content(balanced, balanced, rules).status == PASS
    assert check_gc_content(balanced, low, rules).status == FAIL


def test_gc_clamp_statuses():
    rules = Rules()
    ends_in_g = Primer("f", "ACGTACGTACGTACGTACGG")
    ends_in_a = Primer("f", "ACGTACGTACGTACGTACGA")
    gc_run = Primer("f", "ACGTACGTACGTACGTGGGG")
    assert check_gc_clamp(ends_in_g, ends_in_g).status == PASS
    assert check_gc_clamp(ends_in_a, ends_in_a).status == WARN
    assert check_gc_clamp(gc_run, ends_in_g).status == FAIL


def test_structures_use_free_energy_thresholds():
    rules = Rules()
    weak = thermo.Duplex(length=3, free_energy=-1.0, start=0, end=3, involves_3_prime=False)
    borderline = thermo.Duplex(length=6, free_energy=-7.5, start=0, end=6, involves_3_prime=False)
    strong = thermo.Duplex(length=8, free_energy=-12.0, start=0, end=8, involves_3_prime=False)
    blocked_3_prime = thermo.Duplex(length=5, free_energy=-4.0, start=0, end=5, involves_3_prime=True)

    report = type("Report", (), {})()
    report.forward_hairpin = weak
    report.reverse_hairpin = borderline
    report.forward_self_dimer = weak
    report.reverse_self_dimer = strong
    report.cross_dimer = blocked_3_prime

    assert check_hairpin(report, rules).status == WARN
    assert check_self_dimer(report, rules).status == FAIL
    assert check_cross_dimer(report, rules).status == FAIL


def test_amplicon_check():
    rules = Rules()
    assert check_amplicon([], rules).status == FAIL
    single = Amplicon(start=10, end=110, size=101, forward_sites=1, reverse_sites=1)
    assert check_amplicon([single], rules).status == PASS
    ambiguous = Amplicon(start=10, end=110, size=101, forward_sites=2, reverse_sites=1)
    assert check_amplicon([ambiguous], rules).status == WARN


def test_a_good_pair_passes_every_check():
    pair = PrimerPair("p1", Primer("f", GOOD_FORWARD), Primer("r", GOOD_REVERSE))
    report = evaluate_pair(pair, Rules())
    assert report.verdict == PASS
    assert all(check.status == PASS for check in report.checks)


def test_a_poor_pair_fails():
    pair = PrimerPair("p4", Primer("f", POOR_FORWARD), Primer("r", POOR_REVERSE))
    report = evaluate_pair(pair, Rules())
    assert report.verdict == FAIL
    assert status_of(report, "GC content") == FAIL
    assert status_of(report, "Tm") == FAIL
    assert status_of(report, "Tm difference") == FAIL
