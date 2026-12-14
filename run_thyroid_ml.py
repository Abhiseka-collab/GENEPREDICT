"""Train and cross-validate the tumour versus normal model on a local matrix."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

from bioinformatics.expression_ml import evaluate, format_evaluation, load_expression_matrix


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", help="tab-separated expression file, .gz is accepted")
    args = parser.parse_args()
    try:
        print(format_evaluation(evaluate(load_expression_matrix(args.matrix))))
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
