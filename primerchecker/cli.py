"""The command line interface.

    python primer_checker.py --template sample_data/phix174.fasta \
        --primers sample_data/primers.tsv
"""

import argparse
import sys

from . import thermo
from .checks import FAIL, PASS, WARN, Rules, check_amplicon, evaluate_pair
from .fasta import FastaError, read_fasta
from .primers import PrimerError, read_primer_table
from .template import find_amplicons


def build_parser():
    parser = argparse.ArgumentParser(
        prog="primer_checker.py",
        description="Check PCR primer pairs: length, GC, Tm, GC clamp, hairpin, "
                    "dimers, and the product they make on a template.",
    )
    parser.add_argument("--template", required=True, metavar="FASTA",
                        help="template sequence in FASTA format")
    parser.add_argument("--primers", required=True, metavar="TSV",
                        help="tab separated primer table: pair_id, forward, reverse")
    parser.add_argument("--record", metavar="NAME",
                        help="which record to use when the template file holds several")
    parser.add_argument("--min-product", type=int, default=0, metavar="N",
                        help="shortest product to report, in bp (default: 0)")
    parser.add_argument("--max-product", type=int, default=2000, metavar="N",
                        help="longest product to report, in bp (default: 2000)")
    parser.add_argument("--salt-mm", type=float, default=thermo.DEFAULT_NA_MM,
                        help=f"monovalent salt in mM (default: {thermo.DEFAULT_NA_MM:.0f})")
    parser.add_argument("--mg-mm", type=float, default=thermo.DEFAULT_MG_MM,
                        help=f"Mg2+ in mM (default: {thermo.DEFAULT_MG_MM})")
    parser.add_argument("--dntp-mm", type=float, default=thermo.DEFAULT_DNTP_MM,
                        help=f"dNTPs in mM (default: {thermo.DEFAULT_DNTP_MM})")
    parser.add_argument("--primer-nm", type=float, default=thermo.DEFAULT_PRIMER_NM,
                        help=f"primer concentration in nM (default: {thermo.DEFAULT_PRIMER_NM:.0f})")
    return parser


def main(argv=None):
    """Run the tool. Returns 0 if every pair passes, 1 if any pair fails."""
    args = build_parser().parse_args(argv)
    if args.min_product < 0 or args.max_product <= args.min_product:
        print("error: --max-product must be larger than --min-product", file=sys.stderr)
        return 2

    try:
        template = pick_template(read_fasta(args.template), args.record)
    except FastaError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    except LookupError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    try:
        pairs = read_primer_table(args.primers)
    except PrimerError as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    rules = Rules(max_product=args.max_product)
    reaction = thermo.conditions(
        na_mm=args.salt_mm, mg_mm=args.mg_mm, dntp_mm=args.dntp_mm, primer_nm=args.primer_nm
    )

    print_header(args, template, pairs)

    reports = []
    for pair in pairs:
        report = evaluate_pair(pair, rules, reaction)
        amplicons = find_amplicons(
            template.sequence, pair.forward.sequence, pair.reverse.sequence,
            min_product=args.min_product, max_product=args.max_product,
        )
        report.checks.append(check_amplicon(amplicons, rules))
        reports.append((report, amplicons))
        print_pair_report(report, amplicons)

    print_summary(reports)
    return 1 if any(report.verdict == FAIL for report, _ in reports) else 0


def pick_template(records, name):
    """Choose the record to use when a template file holds more than one."""
    if name is None:
        if len(records) > 1:
            names = ", ".join(record.name for record in records)
            raise LookupError(
                f"the template file holds {len(records)} sequences ({names}); "
                "choose one with --record"
            )
        return records[0]
    for record in records:
        if record.name == name:
            return record
    raise LookupError(f"no record named {name} in the template file")


def print_header(args, template, pairs):
    description = f" - {template.description}" if template.description else ""
    print(f"Template : {args.template}")
    print(f"           {template.name}{description} ({len(template.sequence)} bp)")
    print(f"Primers  : {args.primers} ({len(pairs)} pair(s))")
    print(f"Reaction : {args.salt_mm:.0f} mM Na+, {args.mg_mm} mM Mg2+, "
          f"{args.dntp_mm} mM dNTPs, {args.primer_nm:.0f} nM primer")
    print("Tm model : nearest neighbour (Allawi & SantaLucia 1997), "
          "Owczarzy salt correction")
    print()


def print_pair_report(report, amplicons):
    pair = report.pair
    print(f"Pair {pair.name}")
    print_primer_line("forward", pair.forward, report.forward_tm)
    print_primer_line("reverse", pair.reverse, report.reverse_tm)
    print()
    print(f"  {'check':<14} {'result':<6} detail")
    for check in report.checks:
        print(f"  {check.name:<14} {check.status:<6} {check.detail}")
    print(f"  {'verdict':<14} {report.verdict}")
    print()


def print_primer_line(label, primer, tm):
    print(f"  {label:<8} 5'-{primer.sequence}-3'   {primer.length:>2} nt   "
          f"GC {primer.gc_percent:>4.1f}%   Tm {tm:>4.1f} C")


def print_summary(reports):
    print("Summary")
    print("-" * 62)
    for report, amplicons in reports:
        product = f"{amplicons[0].size} bp at {amplicons[0].start}-{amplicons[0].end}" \
            if amplicons else "no product"
        print(f"{report.pair.name:<8} {report.verdict:<6} {product}")
    print()
    counts = {PASS: 0, WARN: 0, FAIL: 0}
    for report, _ in reports:
        counts[report.verdict] += 1
    print(f"{len(reports)} pair(s) checked: {counts[PASS]} PASS, "
          f"{counts[WARN]} WARN, {counts[FAIL]} FAIL")
