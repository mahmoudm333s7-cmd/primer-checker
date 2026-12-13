# Primer checker

Checks PCR primer pairs before you order them: length, GC content, Tm, 3' GC
clamp, hairpin, self-dimer, cross-dimer between the pair, and then finds the
product the pair makes on a template so you know the amplicon size and
position.

Built on Biopython for the nearest-neighbour thermodynamics.

## Install and run

```bash
pip install -r requirements.txt
python primer_checker.py --template sample_data/phix174.fasta \
    --primers sample_data/primers.tsv
```

The primer table is tab separated: a pair id, the forward primer and the
reverse primer, both written 5' to 3'.

```
pair_id	forward	reverse
p1	CGTGCGTCAAAAATTACGTG	CCATAAACGTGACGATGAGG
```

Options: `--min-product` and `--max-product` set the product size you will
accept (default 0 to 2000 bp), `--record` picks one sequence when the template
file holds several, and `--salt-mm`, `--mg-mm`, `--dntp-mm` and `--primer-nm`
change the reaction conditions used for Tm (defaults: 50 mM Na+, 1.5 mM Mg2+,
0.2 mM dNTPs, 250 nM primer).

The exit code is 0 when every pair passes and 1 when any pair fails, so the
script can run in a pipeline.

## What the output means

```
Pair p1
  forward  5'-CGTGCGTCAAAAATTACGTG-3'   20 nt   GC 45.0%   Tm 60.4 C
  reverse  5'-CCATAAACGTGACGATGAGG-3'   20 nt   GC 50.0%   Tm 60.2 C

  check          result detail
  length         PASS   forward 20 nt, reverse 20 nt (recommended 18-25)
  GC content     PASS   forward 45.0%, reverse 50.0% (recommended 40-60%)
  Tm             PASS   forward 60.4 C, reverse 60.2 C (recommended 57-63 C)
  Tm difference  PASS   0.2 C apart (pass <= 3, fail > 5)
  3' GC clamp    PASS   forward ends in G, reverse ends in G
  hairpin        PASS   forward 3 bp, dG -1.6 kcal/mol, ...
  self-dimer     PASS   forward 4 bp, dG -2.6 kcal/mol, ...
  cross-dimer    PASS   pair 5 bp, dG -4.4 kcal/mol ...
  amplicon       PASS   425 bp at 812-1236
  verdict        PASS
```

| Check | Rule |
| --- | --- |
| length | 18-25 nt passes, 15-17 or 26-30 warns, anything else fails |
| GC content | 40-60% passes, within 5 points of that warns, otherwise fails |
| Tm | 57-63 C passes, within 3 C warns, otherwise fails |
| Tm difference | 3 C apart passes, up to 5 C warns, more fails |
| 3' GC clamp | last base G or C passes; no clamp warns; four G/C in the last five fails |
| hairpin, self-dimer, cross-dimer | dG37 above -6 kcal/mol passes, down to -9 warns, below -9 fails; any structure that pairs the 3' end over 4 bp or more fails outright |
| amplicon | one product passes, several warns, none fails |

Tm is a nearest-neighbour calculation (Allawi & SantaLucia 1997 parameters,
Owczarzy salt correction) at the reaction conditions printed in the header.

Hairpins and dimers are reported as free energy at 37 C (dG37) rather than Tm.
That is the right number for the question: a four base pair stem has a melting
temperature far below any real reaction temperature, yet it still forms and
still blocks the primer. A dG of -9 kcal/mol is the usual cut-off for "this
will cause trouble".

## About the structure model

The dimer and hairpin search slides the two strands past each other, finds the
longest run of complementary bases, and scores that run with the same
nearest-neighbour parameters. It is a simplified model. Primer3 and
Primer-BLAST score every possible alignment with a full thermodynamic model,
so treat this as a fast first pass, not a replacement for them.

## The sample primers

The four pairs in `sample_data/primers.tsv` were designed against phiX174
(NCBI NC_001422.1, 5386 bp) with this tool's own Tm and structure functions:
20-mers, 45-58% GC, Tm 58.5-61.5 C, a G or C at the 3' end, one binding site
each. They have **not** been tested at the bench. Pair `p4` is deliberately
bad (a 16 nt, 31% GC forward primer) so the report shows what a failing pair
looks like: it fails GC content, Tm and Tm difference, and still finds a
product, because a bad primer usually still binds somewhere.

Template provenance: https://www.ncbi.nlm.nih.gov/nuccore/NC_001422.1

## Tests

```bash
python -m pytest tests -q
```

47 tests.

## Layout

```
primer_checker.py              command line entry point
requirements.txt               biopython
primerchecker/fasta.py         reading the template
primerchecker/primers.py       the Primer object and the primer table
primerchecker/thermo.py        Tm, dG37, hairpin and dimer search
primerchecker/template.py      binding sites and amplicons
primerchecker/checks.py        the pass / warn / fail rules
primerchecker/cli.py           argument parsing and printing
tests/                         unit tests
sample_data/                   phiX174 template and a four pair primer table
```
