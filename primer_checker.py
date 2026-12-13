#!/usr/bin/env python3
"""Command line entry point for the primer checker.

Example:
    python primer_checker.py --template sample_data/phix174.fasta \
        --primers sample_data/primers.tsv
"""

import sys

from primerchecker.cli import main

if __name__ == "__main__":
    sys.exit(main())
