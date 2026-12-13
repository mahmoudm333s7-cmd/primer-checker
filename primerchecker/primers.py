"""The Primer object and reading a primer table.

A primer table is a tab separated text file with a header line:

    pair_id    forward                  reverse
    p1         CTGATGGTTATCGCTGCTTC     CGTTTACGGCGTAATACGAC

Primers are always written 5' to 3', the way they are ordered.
"""

from dataclasses import dataclass


class PrimerError(ValueError):
    """Raised when a primer cannot be used."""


@dataclass
class Primer:
    """One short single-stranded DNA sequence."""

    name: str
    sequence: str

    def __post_init__(self):
        cleaned = "".join(self.sequence.split()).upper().replace("U", "T")
        if not cleaned:
            raise PrimerError(f"primer {self.name}: sequence is empty")
        bad = sorted(set(cleaned) - set("ACGTN"))
        if bad:
            raise PrimerError(
                f"primer {self.name}: contains characters that are not DNA: {' '.join(bad)}"
            )
        self.sequence = cleaned

    @property
    def length(self):
        """Number of bases."""
        return len(self.sequence)

    @property
    def gc_percent(self):
        """Percentage of G and C bases, 0-100."""
        gc = self.sequence.count("G") + self.sequence.count("C")
        return gc / self.length * 100

    def last_bases(self, count=5):
        """The last `count` bases at the 3' end."""
        return self.sequence[-count:]


@dataclass
class PrimerPair:
    """A forward and a reverse primer that are meant to work together."""

    name: str
    forward: Primer
    reverse: Primer


def parse_primer_table(text, source="<table>"):
    """Read a tab separated primer table and return a list of PrimerPair."""
    pairs = []
    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        columns = [column.strip() for column in line.split("\t")]
        if columns[0].lower() in ("pair_id", "pair", "name"):
            continue  # header line
        if len(columns) < 3:
            raise PrimerError(
                f"{source}: line {line_number}: expected 3 tab separated columns "
                "(pair_id, forward primer, reverse primer)"
            )
        name, forward, reverse = columns[0], columns[1], columns[2]
        pairs.append(
            PrimerPair(
                name=name,
                forward=Primer(name=f"{name} forward", sequence=forward),
                reverse=Primer(name=f"{name} reverse", sequence=reverse),
            )
        )
    if not pairs:
        raise PrimerError(f"{source}: no primer pairs found")
    return pairs


def read_primer_table(path):
    """Read a primer table from disk."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            text = handle.read()
    except OSError as error:
        raise PrimerError(f"cannot read {path}: {error.strerror}") from error
    return parse_primer_table(text, source=str(path))
