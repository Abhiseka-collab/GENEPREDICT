"""Save the sample VCF's batch QC results to reports/ as JSON and CSV."""

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(REPO_ROOT / "src"))

from bioinformatics import load_synthetic_vcf_file
from reporting.export import batch_to_csv, batch_to_json

if __name__ == "__main__":
    summary = load_synthetic_vcf_file(REPO_ROOT / "data" / "sample_synthetic.vcf")
    out_dir = REPO_ROOT / "reports"
    out_dir.mkdir(exist_ok=True)
    for name, text in (
        ("batch_qc.json", batch_to_json(summary)),
        ("batch_qc.csv", batch_to_csv(summary)),
    ):
        (out_dir / name).write_text(text, encoding="utf-8", newline="\n")
        print(f"Saved reports/{name}")
