"""Finding where primers bind on the template, and what product they make.

Both primers are given 5' to 3'. The forward primer binds the plus strand as
written. The reverse primer binds the minus strand, so its reverse complement
is what is searched for on the plus strand.
"""

import re
from dataclasses import dataclass

from Bio.Seq import reverse_complement


@dataclass
class Amplicon:
    """One possible PCR product.

    `start` and `end` are 1-based positions on the template, inclusive, and
    `size` is the number of bases from the first base of the forward primer to
    the last base of the reverse primer binding site.
    """

    start: int
    end: int
    size: int
    forward_sites: int
    reverse_sites: int

    @property
    def ambiguous(self):
        """True when a primer binds more than once, so the product is not unique."""
        return self.forward_sites > 1 or self.reverse_sites > 1


def _pattern(primer):
    """Turn a primer into a regular expression, where N matches any base."""
    parts = ["." if base == "N" else re.escape(base) for base in primer.upper()]
    return re.compile("".join(parts))


def find_sites(template, primer):
    """Return every 1-based (start, end) where the primer matches the plus strand."""
    pattern = _pattern(primer)
    # A zero-width lookahead advances by one base, so overlapping matches
    # are counted instead of being skipped by re.finditer's normal behaviour.
    lookahead = re.compile(f"(?=({pattern.pattern}))")
    primer_length = len(primer)
    return [
        (match.start() + 1, match.start() + primer_length)
        for match in lookahead.finditer(template)
    ]


def find_amplicons(template, forward, reverse, min_product=0, max_product=2000):
    """Return every product the pair can make, smallest first.

    A product needs the forward primer binding upstream of the reverse primer
    binding site, both on the same template.
    """
    template = template.upper()
    forward_sites = find_sites(template, forward)
    reverse_sites = find_sites(template, reverse_complement(reverse))

    amplicons = []
    for forward_start, forward_end in forward_sites:
        for reverse_start, reverse_end in reverse_sites:
            if reverse_start <= forward_end:
                continue  # wrong order, or the primers overlap
            size = reverse_end - forward_start + 1
            if min_product <= size <= max_product:
                amplicons.append(
                    Amplicon(
                        start=forward_start,
                        end=reverse_end,
                        size=size,
                        forward_sites=len(forward_sites),
                        reverse_sites=len(reverse_sites),
                    )
                )
    amplicons.sort(key=lambda amplicon: amplicon.size)
    return amplicons
