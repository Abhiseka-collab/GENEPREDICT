"""Show expected genotype frequencies for a chosen allele frequency."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from genetics.population import autosomal_frequencies, x_linked_frequencies
from reporting.population import format_population_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("q", type=float, help="allele frequency from 0 to 1, e.g. 0.01")
    parser.add_argument("--x-linked", action="store_true", help="use the X-linked model")
    args = parser.parse_args()

    calculate = x_linked_frequencies if args.x_linked else autosomal_frequencies
    try:
        print(format_population_report(calculate(args.q)))
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
