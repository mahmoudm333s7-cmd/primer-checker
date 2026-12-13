"""Melting temperatures, hairpins and primer dimers.

All the numbers come from nearest-neighbour thermodynamics: Biopython's
`Bio.SeqUtils.MeltingTemp` provides the parameters (Allawi & SantaLucia 1997
for the duplex, as used by Biopython's Tm_NN default) and the salt correction.

Two different questions are answered here, and they need two different numbers:

* Will the primer melt off the template at the annealing temperature?
  That is the melting temperature, Tm, in Celsius.
* Will the primer fold back on itself or stick to its partner or to a copy of
  itself? That is a stability question, so it is reported as the free energy of
  the structure at 37 C, dG37, in kcal/mol. More negative means more stable and
  more of a problem. Tm is a poor measure here because a short stem has a
  melting temperature far below any real reaction temperature, yet still forms.

The structure search is a simplified model: it slides the two strands past each
other, finds the longest run of complementary bases and scores that run. Real
design tools such as Primer3 score every possible alignment. This one is
deliberately simpler and easier to read.
"""

from dataclasses import dataclass

from Bio.Seq import reverse_complement
from Bio.SeqUtils import MeltingTemp

DEFAULT_NA_MM = 50.0
DEFAULT_MG_MM = 1.5
DEFAULT_DNTP_MM = 0.2
DEFAULT_PRIMER_NM = 250.0

# The nearest-neighbour parameter table Biopython uses by default.
NN_TABLE = MeltingTemp.DNA_NN3

COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}

# A structure is only reported when the complementary run is at least this long.
MIN_RUN = 3

# Temperature at which the free energy of a structure is reported.
STRUCTURE_TEMPERATURE_C = 37.0


class ThermoError(ValueError):
    """Raised when a sequence cannot be used for a thermodynamic calculation."""


def _check_dna(sequence):
    """Raise ThermoError unless the sequence is plain A/C/G/T."""
    bad = sorted(set(sequence) - set("ACGT"))
    if bad:
        raise ThermoError(
            f"cannot calculate thermodynamics for a sequence containing "
            f"{' '.join(bad)}; only A, C, G and T are supported"
        )


def conditions(na_mm=DEFAULT_NA_MM, mg_mm=DEFAULT_MG_MM, dntp_mm=DEFAULT_DNTP_MM,
               primer_nm=DEFAULT_PRIMER_NM):
    """Bundle the reaction conditions into one dict for the functions below."""
    return {
        "na_mm": na_mm,
        "mg_mm": mg_mm,
        "dntp_mm": dntp_mm,
        "primer_nm": primer_nm,
    }


def melting_temperature(sequence, **reaction):
    """Nearest-neighbour melting temperature of a primer bound to its target, in C."""
    sequence = sequence.upper()
    _check_dna(sequence)
    if len(sequence) < 4:
        return 0.0
    value = MeltingTemp.Tm_NN(
        sequence,
        Na=reaction.get("na_mm", DEFAULT_NA_MM),
        Mg=reaction.get("mg_mm", DEFAULT_MG_MM),
        dNTPs=reaction.get("dntp_mm", DEFAULT_DNTP_MM),
        dnac1=reaction.get("primer_nm", DEFAULT_PRIMER_NM),
        dnac2=reaction.get("primer_nm", DEFAULT_PRIMER_NM),
        saltcorr=5,
    )
    return max(0.0, value)


def _enthalpy_and_entropy(sequence, selfcomplementary=False):
    """Add up the nearest-neighbour dH and dS terms of a perfect duplex.

    This follows the same terms Biopython's Tm_NN uses: one general initiation
    term, a term for the two terminal base pairs, a penalty when the 5' end is
    T or the 3' end is A, and one term per dinucleotide step.
    """
    delta_h = NN_TABLE["init"][0]
    delta_s = NN_TABLE["init"][1]

    if set(sequence) == {"A", "T"}:
        delta_h += NN_TABLE["init_allA/T"][0]
        delta_s += NN_TABLE["init_allA/T"][1]
    else:
        delta_h += NN_TABLE["init_oneG/C"][0]
        delta_s += NN_TABLE["init_oneG/C"][1]

    if sequence.startswith("T") or sequence.endswith("A"):
        delta_h += NN_TABLE["init_5T/A"][0]
        delta_s += NN_TABLE["init_5T/A"][1]

    terminal_bases = sequence[0] + sequence[-1]
    at_ends = terminal_bases.count("A") + terminal_bases.count("T")
    gc_ends = terminal_bases.count("G") + terminal_bases.count("C")
    delta_h += NN_TABLE["init_A/T"][0] * at_ends + NN_TABLE["init_G/C"][0] * gc_ends
    delta_s += NN_TABLE["init_A/T"][1] * at_ends + NN_TABLE["init_G/C"][1] * gc_ends

    for position in range(len(sequence) - 1):
        step = sequence[position:position + 2]
        key = step + "/" + _complement(step)
        parameters = NN_TABLE.get(key) or NN_TABLE[key[::-1]]
        delta_h += parameters[0]
        delta_s += parameters[1]

    # A duplex whose two strands are the same molecule loses rotational
    # freedom when it closes, so it pays a symmetry penalty.
    if selfcomplementary and sequence == reverse_complement(sequence):
        delta_h += NN_TABLE["sym"][0]
        delta_s += NN_TABLE["sym"][1]
    return delta_h, delta_s


def _complement(sequence):
    """Complement of a short sequence, written in the same direction."""
    return "".join(COMPLEMENT[base] for base in sequence)


def duplex_free_energy(sequence, selfcomplementary=False,
                       temperature_c=STRUCTURE_TEMPERATURE_C):
    """Free energy of forming this duplex, in kcal/mol (negative is favourable)."""
    sequence = sequence.upper()
    _check_dna(sequence)
    if len(sequence) < 2:
        return 0.0
    delta_h, delta_s = _enthalpy_and_entropy(sequence, selfcomplementary)
    temperature_k = temperature_c + 273.15
    return delta_h - temperature_k * delta_s / 1000.0


@dataclass
class Duplex:
    """The most stable complementary run found between two sequences.

    `length` is the number of base pairs, `free_energy` is dG37 in kcal/mol,
    and `start`/`end` are 0-based positions in the first sequence.
    `involves_3_prime` is True when the run reaches the 3' end of either
    primer, which is the case that blocks the polymerase.
    """

    length: int
    free_energy: float
    start: int
    end: int
    involves_3_prime: bool

    @property
    def found(self):
        """True when at least one complementary run was found."""
        return self.length >= MIN_RUN


def _pairs(base_a, base_b):
    """True when two bases form a Watson-Crick pair."""
    return COMPLEMENT.get(base_a) == base_b


def _runs_of_matches(first, partner, offset):
    """Return (start, length) runs where first[i] pairs with partner[i - offset]."""
    runs = []
    run_start = None
    for index in range(len(first)):
        other = index - offset
        paired = 0 <= other < len(partner) and _pairs(first[index], partner[other])
        if paired and run_start is None:
            run_start = index
        elif not paired and run_start is not None:
            runs.append((run_start, index - run_start))
            run_start = None
    if run_start is not None:
        runs.append((run_start, len(first) - run_start))
    return runs


def best_duplex(first, second, selfcomplementary=False):
    """Find the most stable complementary run between two primers.

    `second` is written 5' to 3' like a real primer. To line the two strands
    up in the same direction, `second` is reversed: its 3' end then sits at
    position 0 of the partner string, and bases are compared for
    complementarity position by position.
    """
    first = first.upper()
    second = second.upper()
    _check_dna(first)
    _check_dna(second)

    partner = second[::-1]
    best = Duplex(length=0, free_energy=0.0, start=0, end=0, involves_3_prime=False)

    for offset in range(-(len(partner) - 1), len(first)):
        for start, length in _runs_of_matches(first, partner, offset):
            if length < MIN_RUN:
                continue
            energy = duplex_free_energy(first[start:start + length], selfcomplementary)
            if energy < best.free_energy:
                # The run reaches the 3' end of `first` when it ends at its last
                # base, and the 3' end of `second` when it starts at partner
                # position 0, because partner is the reverse complement of
                # `second`.
                reaches_3_prime = (start + length == len(first)) or (start - offset == 0)
                best = Duplex(length=length, free_energy=energy, start=start,
                              end=start + length, involves_3_prime=reaches_3_prime)
    return best


def homodimer(primer):
    """A primer pairing with another copy of itself."""
    return best_duplex(primer, primer, selfcomplementary=True)


def heterodimer(forward, reverse):
    """Two different primers pairing with each other."""
    return best_duplex(forward, reverse, selfcomplementary=False)


def hairpin(primer, min_stem=MIN_RUN):
    """A primer folding back on itself.

    A hairpin needs a stem of complementary bases and a loop of at least three
    bases between the two halves of the stem, so the stem is looked for at
    every pair of positions that leaves room for a loop.
    """
    sequence = primer.upper()
    _check_dna(sequence)
    best = Duplex(length=0, free_energy=0.0, start=0, end=0, involves_3_prime=False)
    length = len(sequence)

    for stem in range(min_stem, length // 2 + 1):
        for left in range(0, length - 2 * stem - 2):
            for right in range(left + stem + 3, length - stem + 1):
                left_side = sequence[left:left + stem]
                right_side = sequence[right:right + stem]
                if left_side != reverse_complement(right_side):
                    continue
                energy = duplex_free_energy(left_side, selfcomplementary=True)
                if energy < best.free_energy:
                    best = Duplex(
                        length=stem,
                        free_energy=energy,
                        start=left,
                        end=right + stem,
                        involves_3_prime=(right + stem == length),
                    )
    return best
