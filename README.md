# GENEPREDICT

An educational genomics prototype in Python. It reads synthetic variant data, applies quality checks and calculates Mendelian inheritance probabilities.

> **Not a clinical tool.** It does not diagnose disease or predict a real person's risk. Use synthetic data only.

## Features

- Parses a simplified, tab-separated VCF format and reports the line number of bad input
- Reads each ALT allele of a multi-allele row as a separate variant
- Applies prototype quality control: FILTER label, QUAL >= 20 and DP >= 10
- Produces a batch QC report with the reason for each failure
- Calculates autosomal recessive, autosomal dominant and X-linked probabilities
- Connects a variant that passed QC to a user-supplied inheritance scenario

## Quick start

Requires Python 3.10 or later. No third-party packages are needed. Run these from the repository root.

```
python -m unittest discover -s tests -v
python run_batch_report.py
python run_scenario.py CFTR recessive 1 1
python run_scenario.py F8 x_linked 1 0
```

The two numbers are each parent's ALT allele copies (0, 1 or 2). In `x_linked` mode the first is the XX parent and the second is the XY parent (0 or 1).

The inheritance mode and genotypes are supplied by the user, never inferred. Treating the ALT allele as pathogenic is a teaching assumption.

## Project structure

| Path | Contents |
|---|---|
| `src/genetics` | Allele and genotype models |
| `src/inheritance` | Mendelian calculations |
| `src/bioinformatics` | Variant parsing and QC |
| `src/reporting` | Text reports and scenarios |
| `data` | Synthetic sample VCF |
| `tests` | Unit tests |

## Limitations

- QC thresholds are illustrative, not validated sequencing standards
- ALT alleles of a multi-allele row share the same QUAL and DP
- One pathogenic allele per gene; no compound heterozygosity
- No penetrance, expressivity, de novo mutations or X-inactivation

## Roadmap

The long-term aim is a genomic intelligence and molecular diagnostic research platform. None of the items below is built yet.

1. Export reports as JSON and CSV
2. Genetic risk calculation using documented, cited models
3. Variant annotation from public reference databases
4. Educational pharmacogenomics examples from published guidelines
5. Machine learning experiments on public research datasets
6. Hardware integration
