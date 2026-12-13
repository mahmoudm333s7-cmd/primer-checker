"""Check PCR primer pairs before ordering them.

Modules:
    fasta     - reading the template FASTA file
    primers   - the Primer object and reading the primer table
    thermo    - melting temperatures, hairpins and dimers (uses Biopython)
    template  - finding where a primer binds and what product it makes
    checks    - the pass/warn/fail rules
    cli       - the command line interface
"""

__version__ = "1.0.0"
