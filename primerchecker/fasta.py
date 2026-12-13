"""Reading the template sequence."""

from dataclasses import dataclass


class FastaError(ValueError):
    """Raised when the template file cannot be read."""


@dataclass
class FastaRecord:
    name: str
    description: str
    sequence: str


def parse_fasta(text, source="<text>"):
    """Return a list of FastaRecord objects, one per sequence in the file."""
    records = []
    name = None
    description = ""
    chunks = []

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append(_make_record(name, description, chunks, source, line_number))
            header = line[1:].strip()
            if not header:
                raise FastaError(f"{source}: line {line_number}: header line is empty")
            parts = header.split(None, 1)
            name = parts[0]
            description = parts[1] if len(parts) > 1 else ""
            chunks = []
        else:
            if name is None:
                raise FastaError(f"{source}: line {line_number}: sequence before the first header")
            chunks.append(line)

    if name is not None:
        records.append(_make_record(name, description, chunks, source, len(text.splitlines())))
    if not records:
        raise FastaError(f"{source}: no sequences found")
    return records


def _make_record(name, description, chunks, source, line_number):
    sequence = "".join(chunks).upper()
    if not sequence:
        raise FastaError(f"{source}: line {line_number}: sequence '{name}' has no bases")
    bad = sorted(set(sequence) - set("ACGTN"))
    if bad:
        raise FastaError(
            f"{source}: line {line_number}: sequence '{name}' contains characters "
            f"that are not DNA: {' '.join(bad)}"
        )
    return FastaRecord(name=name, description=description, sequence=sequence)


def read_fasta(path):
    """Read a FASTA file from disk."""
    try:
        with open(path, "r", encoding="utf-8") as handle:
            text = handle.read()
    except OSError as error:
        raise FastaError(f"cannot read {path}: {error.strerror}") from error
    return parse_fasta(text, source=str(path))
