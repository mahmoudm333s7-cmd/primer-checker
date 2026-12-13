"""The rules a primer pair has to pass.

Every check returns one of three results:

    PASS  within the recommended range
    WARN  outside the range but probably still usable
    FAIL  will probably not work, or will work badly

The limits live in the Rules class so they are easy to find and change.
"""

from dataclasses import dataclass, field

from . import thermo
from .primers import Primer, PrimerPair

PASS = "PASS"
WARN = "WARN"
FAIL = "FAIL"

STATUS_ORDER = (FAIL, WARN, PASS)


@dataclass
class Rules:
    """Recommended ranges for PCR primers."""

    min_length: int = 18
    max_length: int = 25
    min_gc: float = 40.0
    max_gc: float = 60.0
    min_tm: float = 57.0
    max_tm: float = 63.0
    warn_pair_tm_difference: float = 3.0
    max_pair_tm_difference: float = 5.0
    # Structures less stable than these are fine; dG37 in kcal/mol.
    warn_structure_energy: float = -6.0
    max_structure_energy: float = -9.0
    # Longest product to look for on the template.
    max_product: int = 2000


@dataclass
class Check:
    """One named result."""

    name: str
    status: str
    detail: str


@dataclass
class PairReport:
    """Everything measured for one primer pair, and the checks on it."""

    pair: PrimerPair
    forward_tm: float
    reverse_tm: float
    forward_hairpin: thermo.Duplex
    reverse_hairpin: thermo.Duplex
    forward_self_dimer: thermo.Duplex
    reverse_self_dimer: thermo.Duplex
    cross_dimer: thermo.Duplex
    checks: list = field(default_factory=list)

    @property
    def verdict(self):
        """The worst status of all the checks."""
        return worst(check.status for check in self.checks)


def worst(statuses):
    """Return the most serious of several statuses."""
    statuses = list(statuses)
    for status in STATUS_ORDER:
        if status in statuses:
            return status
    return PASS


def evaluate_pair(pair, rules, reaction=None):
    """Run every check on one pair and return a PairReport."""
    reaction = reaction or thermo.conditions()
    forward, reverse = pair.forward, pair.reverse

    report = PairReport(
        pair=pair,
        forward_tm=thermo.melting_temperature(forward.sequence, **reaction),
        reverse_tm=thermo.melting_temperature(reverse.sequence, **reaction),
        forward_hairpin=thermo.hairpin(forward.sequence),
        reverse_hairpin=thermo.hairpin(reverse.sequence),
        forward_self_dimer=thermo.homodimer(forward.sequence),
        reverse_self_dimer=thermo.homodimer(reverse.sequence),
        cross_dimer=thermo.heterodimer(forward.sequence, reverse.sequence),
    )

    report.checks = [
        check_length(forward, reverse, rules),
        check_gc_content(forward, reverse, rules),
        check_tm(report, rules),
        check_tm_difference(report, rules),
        check_gc_clamp(forward, reverse),
        check_hairpin(report, rules),
        check_self_dimer(report, rules),
        check_cross_dimer(report, rules),
    ]
    return report


def _length_status(length, rules):
    if rules.min_length <= length <= rules.max_length:
        return PASS
    if rules.min_length - 3 <= length <= rules.max_length + 5:
        return WARN
    return FAIL


def check_length(forward, reverse, rules):
    """Primers that are too short bind weakly; too long ones cost more and misprime more."""
    statuses = [_length_status(primer.length, rules) for primer in (forward, reverse)]
    detail = (f"forward {forward.length} nt, reverse {reverse.length} nt "
              f"(recommended {rules.min_length}-{rules.max_length})")
    return Check("length", worst(statuses), detail)


def _gc_status(gc_percent, rules):
    if rules.min_gc <= gc_percent <= rules.max_gc:
        return PASS
    if rules.min_gc - 5 <= gc_percent <= rules.max_gc + 5:
        return WARN
    return FAIL


def check_gc_content(forward, reverse, rules):
    """40-60% GC keeps the Tm in a workable range and avoids repeats."""
    statuses = [_gc_status(primer.gc_percent, rules) for primer in (forward, reverse)]
    detail = (f"forward {forward.gc_percent:.1f}%, reverse {reverse.gc_percent:.1f}% "
              f"(recommended {rules.min_gc:.0f}-{rules.max_gc:.0f}%)")
    return Check("GC content", worst(statuses), detail)


def _tm_status(tm, rules):
    if rules.min_tm <= tm <= rules.max_tm:
        return PASS
    if rules.min_tm - 3 <= tm <= rules.max_tm + 3:
        return WARN
    return FAIL


def check_tm(report, rules):
    """Both primers should melt near the annealing temperature."""
    statuses = [_tm_status(report.forward_tm, rules), _tm_status(report.reverse_tm, rules)]
    detail = (f"forward {report.forward_tm:.1f} C, reverse {report.reverse_tm:.1f} C "
              f"(recommended {rules.min_tm:.0f}-{rules.max_tm:.0f} C)")
    return Check("Tm", worst(statuses), detail)


def check_tm_difference(report, rules):
    """Primers that melt far apart anneal at different temperatures."""
    difference = abs(report.forward_tm - report.reverse_tm)
    if difference <= rules.warn_pair_tm_difference:
        status = PASS
    elif difference <= rules.max_pair_tm_difference:
        status = WARN
    else:
        status = FAIL
    detail = (f"{difference:.1f} C apart "
              f"(pass <= {rules.warn_pair_tm_difference:.0f}, "
              f"fail > {rules.max_pair_tm_difference:.0f})")
    return Check("Tm difference", status, detail)


def _clamp_status(primer):
    last_five = primer.last_bases(5)
    gc_in_last_five = last_five.count("G") + last_five.count("C")
    if gc_in_last_five >= 4:
        return FAIL, f"ends in {last_five} (a run of G/C bases misprimes)"
    if primer.sequence[-1] in "GC":
        return PASS, f"ends in {primer.sequence[-1]}"
    return WARN, f"ends in {primer.sequence[-1]} (no G/C clamp)"


def check_gc_clamp(forward, reverse):
    """A G or C at the 3' end holds the primer down; a run of them misprimes."""
    forward_status, forward_detail = _clamp_status(forward)
    reverse_status, reverse_detail = _clamp_status(reverse)
    detail = f"forward {forward_detail}, reverse {reverse_detail}"
    return Check("3' GC clamp", worst([forward_status, reverse_status]), detail)


def _structure_status(duplex, rules, label):
    if not duplex.found:
        return PASS, f"{label} none"
    if duplex.involves_3_prime and duplex.length >= 4:
        return FAIL, (f"{label} {duplex.length} bp, dG {duplex.free_energy:.1f} kcal/mol, "
                      "3' end is paired")
    if duplex.free_energy <= rules.max_structure_energy:
        return FAIL, f"{label} {duplex.length} bp, dG {duplex.free_energy:.1f} kcal/mol"
    if duplex.free_energy <= rules.warn_structure_energy:
        return WARN, f"{label} {duplex.length} bp, dG {duplex.free_energy:.1f} kcal/mol"
    return PASS, f"{label} {duplex.length} bp, dG {duplex.free_energy:.1f} kcal/mol"


def check_hairpin(report, rules):
    """A primer that folds back on itself cannot bind the template."""
    forward_status, forward_detail = _structure_status(report.forward_hairpin, rules, "forward")
    reverse_status, reverse_detail = _structure_status(report.reverse_hairpin, rules, "reverse")
    detail = (f"{forward_detail}, {reverse_detail} "
              f"(pass above {rules.warn_structure_energy:.0f}, fail below "
              f"{rules.max_structure_energy:.0f} kcal/mol)")
    return Check("hairpin", worst([forward_status, reverse_status]), detail)


def check_self_dimer(report, rules):
    """Two copies of the same primer sticking together."""
    forward_status, forward_detail = _structure_status(report.forward_self_dimer, rules, "forward")
    reverse_status, reverse_detail = _structure_status(report.reverse_self_dimer, rules, "reverse")
    detail = (f"{forward_detail}, {reverse_detail} "
              f"(pass above {rules.warn_structure_energy:.0f}, fail below "
              f"{rules.max_structure_energy:.0f} kcal/mol)")
    return Check("self-dimer", worst([forward_status, reverse_status]), detail)


def check_cross_dimer(report, rules):
    """The two primers of the pair sticking to each other instead of the template."""
    status, detail = _structure_status(report.cross_dimer, rules, "pair")
    detail = (f"{detail} (pass above {rules.warn_structure_energy:.0f}, fail below "
              f"{rules.max_structure_energy:.0f} kcal/mol)")
    return Check("cross-dimer", status, detail)


def check_amplicon(amplicons, rules):
    """Does the pair actually make one clear product on this template?"""
    if not amplicons:
        return Check("amplicon", FAIL,
                     f"no product up to {rules.max_product} bp on this template")
    product = amplicons[0]
    if product.ambiguous:
        return Check(
            "amplicon", WARN,
            f"{len(amplicons)} possible product(s); the primers bind "
            f"{product.forward_sites} and {product.reverse_sites} times",
        )
    return Check("amplicon", PASS, f"{product.size} bp at {product.start}-{product.end}")
