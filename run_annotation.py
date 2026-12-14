"""Print the annotation report for the synthetic sample VCF."""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT / "src"))

from bioinformatics import load_synthetic_vcf_file
from bioinformatics.annotation import load_annotations
from reporting.annotation_report import format_annotation_report

if __name__ == "__main__":
    summary = load_synthetic_vcf_file(REPO_ROOT / "data" / "sample_synthetic.vcf")
    table = load_annotations(REPO_ROOT / "data" / "sample_annotations.tsv")
    print(format_annotation_report(summary, table))
