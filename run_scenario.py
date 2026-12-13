"""Run one educational inheritance scenario on a variant from the sample VCF."""

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT / "src"))

from bioinformatics import load_synthetic_vcf_file
from reporting.scenario import INHERITANCE_MODES, format_variant_scenario_report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gene", help="gene symbol in the sample VCF, e.g. CFTR")
    parser.add_argument("mode", choices=INHERITANCE_MODES)
    parser.add_argument("parent_1", type=int, help="ALT copies (XX parent if x_linked)")
    parser.add_argument("parent_2", type=int, help="ALT copies (XY parent if x_linked)")
    args = parser.parse_args()

    summary = load_synthetic_vcf_file(REPO_ROOT / "data" / "sample_synthetic.vcf")
    matches = [v for v in summary.parsed_variants if v.gene == args.gene.upper()]
    if len(matches) != 1:
        parser.error(f"expected one variant for gene {args.gene!r}, found {len(matches)}")

    try:
        print(format_variant_scenario_report(matches[0], args.mode, args.parent_1, args.parent_2))
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
