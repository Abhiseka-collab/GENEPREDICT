# GENEPREDICT

An educational genomics prototype in Python. It reads synthetic variant data, applies quality checks and calculates Mendelian inheritance probabilities.

> **Not a clinical tool.** It does not diagnose disease or predict a real person's risk. Use synthetic data only.

## Features

- Parses a simplified, tab-separated VCF format and reports the line number of bad input
- Reads each ALT allele of a multi-allele row as a separate variant
- Applies prototype quality control: FILTER label, QUAL >= 20 and DP >= 10
- Produces a batch QC report with the reason for each failure
- Calculates autosomal recessive, autosomal dominant and X-linked probabilities
- Gates a user-supplied inheritance scenario on a variant that passed QC and has a matching chromosome type. The probabilities depend only on the parental ALT copy numbers you supply, not on the variant itself
- Exports batch QC results as JSON and CSV
- Estimates Hardy-Weinberg genotype frequencies from an allele frequency
- Adds annotations from a local table of invented teaching data
- Trains a tumour versus normal classifier on public thyroid cancer expression data

## Quick start

Requires Python 3.10 or later. Only the machine learning model needs third-party packages. Run these from the repository root.

```
python -m unittest discover -s tests -v
python run_batch_report.py
python run_scenario.py CFTR recessive 1 1
python run_scenario.py F8 x_linked 1 0
python run_export.py
python run_hardy_weinberg.py 0.01
python run_hardy_weinberg.py 0.1 --x-linked
python run_annotation.py
```

The two numbers are each parent's ALT allele copies (0, 1 or 2). In `x_linked` mode the first is the XX parent and the second is the XY parent (0 or 1).

The inheritance mode and genotypes are supplied by the user, never inferred. Treating the ALT allele as pathogenic is a teaching assumption.

X-linked reports give probabilities for each sex once the child's sex is known (for example, a carrier mother and unaffected father give 50% of daughters as carriers and 50% of sons with the pathogenic allele). A separate line gives the share of all offspring.

## Development

```
python -m pip install -e ".[ml,dev]"
ruff check src tests run_*.py
mypy
python -m unittest discover -s tests -v
```

The same checks run in GitHub Actions on Python 3.10 to 3.13.

## Thyroid expression model

Install the extra packages:

```
python -m pip install -r requirements-ml.txt
```

Download the `TCGA.THCA.sampleMap/HiSeqV2` gene expression file (IlluminaHiSeq, TCGA Hub) from [UCSC Xena](https://xenabrowser.net/datapages/), save it as `external_data/HiSeqV2.gz`, then run:

```
python run_thyroid_ml.py external_data/HiSeqV2.gz
```

Logistic regression, 5-fold cross-validation grouped by patient, with genes selected inside each training fold:

| Measure | Result |
|---|---|
| Tumour samples correct | 501 of 505 |
| Normal samples correct | 58 of 59 |
| Sensitivity | 0.992 |
| Specificity | 0.983 |
| Balanced accuracy | 0.988 |

Eight samples of other types were excluded. Tumour and normal tissue differ strongly, so this score does not show clinical usefulness. It has not been validated on an independent dataset.

## Project structure

| Path | Contents |
|---|---|
| `src/genetics` | Allele and genotype models |
| `src/inheritance` | Mendelian calculations |
| `src/bioinformatics` | Variant parsing and QC |
| `src/reporting` | Text reports and scenarios |
| `data` | Synthetic sample VCF and annotations |
| `tests` | Unit tests |

## Limitations

- QC thresholds are illustrative, not validated sequencing standards
- ALT alleles of a multi-allele row share the same QUAL and DP
- One pathogenic allele per gene; no compound heterozygosity
- No penetrance, expressivity, de novo mutations or X-inactivation
- Hardy-Weinberg figures describe an idealised population, not one person
- Annotations are invented; no public database is connected

## Roadmap

The long-term aim is a genomic intelligence and molecular diagnostic research platform. None of the items below is built yet.

1. Variant annotation from public reference databases
2. Educational pharmacogenomics examples from published guidelines
3. Validate the expression model on an independent dataset
4. Hardware integration
