"""Print the batch QC report for the synthetic sample VCF."""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT / "src"))

from bioinformatics import load_synthetic_vcf_file
from reporting import format_batch_qc_report

if __name__ == "__main__":
    summary = load_synthetic_vcf_file(REPO_ROOT / "data" / "sample_synthetic.vcf")
    print(format_batch_qc_report(summary))
