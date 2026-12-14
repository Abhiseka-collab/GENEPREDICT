"""Classify tumour versus normal samples from a gene expression matrix.

Non-clinical research and educational prototype module. Expects a tab-separated
matrix with genes in rows and TCGA sample barcodes in columns.
Requires pandas and scikit-learn.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.feature_selection import SelectKBest, VarianceThreshold, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.pipeline import Pipeline, make_pipeline
from sklearn.preprocessing import StandardScaler

# TCGA sample type codes: 01 is primary tumour, 11 is solid tissue normal.
SAMPLE_TYPES = {"01": 1, "11": 0}
_BARCODE = re.compile(r"^(TCGA-\w{2}-\w{4})-(\d{2})")


@dataclass(frozen=True)
class ExpressionData:
    """Samples in rows, genes in columns, with labels and patient identifiers."""

    values: np.ndarray
    labels: np.ndarray
    patients: np.ndarray
    genes: tuple[str, ...]
    skipped_samples: int


@dataclass(frozen=True)
class EvaluationResult:
    """Cross-validated counts, where tumour is the positive class."""

    true_tumour: int
    false_normal: int
    true_normal: int
    false_tumour: int
    folds: int
    skipped_samples: int
    top_genes: tuple[str, ...]

    @property
    def sensitivity(self) -> float:
        return self.true_tumour / (self.true_tumour + self.false_normal)

    @property
    def specificity(self) -> float:
        return self.true_normal / (self.true_normal + self.false_tumour)

    @property
    def balanced_accuracy(self) -> float:
        return (self.sensitivity + self.specificity) / 2


def load_expression_matrix(file_path: str | Path) -> ExpressionData:
    """Load primary tumour and normal samples; other sample types are skipped."""
    table = pd.read_csv(file_path, sep="\t", index_col=0)
    columns, labels, patients = [], [], []
    for name in table.columns:
        match = _BARCODE.match(str(name))
        if match and match.group(2) in SAMPLE_TYPES:
            columns.append(name)
            labels.append(SAMPLE_TYPES[match.group(2)])
            patients.append(match.group(1))

    if set(labels) != {0, 1}:
        raise ValueError("Matrix needs both TCGA tumour (-01) and normal (-11) samples.")

    values = table[columns].to_numpy(dtype=float).T
    if not np.isfinite(values).all():
        raise ValueError("Expression matrix contains missing or non-finite values.")

    return ExpressionData(
        values=values,
        labels=np.array(labels),
        patients=np.array(patients),
        genes=tuple(str(gene) for gene in table.index),
        skipped_samples=len(table.columns) - len(columns),
    )


def _build_model(gene_count: int) -> Pipeline:
    return make_pipeline(
        VarianceThreshold(),
        SelectKBest(f_classif, k=min(100, gene_count)),
        StandardScaler(),
        LogisticRegression(class_weight="balanced", max_iter=5000),
    )


def evaluate(data: ExpressionData, folds: int = 5, seed: int = 42) -> EvaluationResult:
    """Cross-validate with patients kept together and genes chosen per training fold."""
    for label in (0, 1):
        if len(set(data.patients[data.labels == label])) < folds:
            raise ValueError(f"Each class needs at least {folds} patients.")

    splitter = StratifiedGroupKFold(n_splits=folds, shuffle=True, random_state=seed)
    predicted = np.empty_like(data.labels)
    for train, test in splitter.split(data.values, data.labels, data.patients):
        model = _build_model(data.values.shape[1])
        model.fit(data.values[train], data.labels[train])
        predicted[test] = model.predict(data.values[test])

    # Fitted on all samples only to describe influential genes, not to score.
    final = _build_model(data.values.shape[1]).fit(data.values, data.labels)
    kept = np.array(data.genes)[final[0].get_support()][final[1].get_support()]
    order = np.argsort(-np.abs(final[-1].coef_[0]))[:10]

    tumour, normal = data.labels == 1, data.labels == 0
    return EvaluationResult(
        true_tumour=int((predicted[tumour] == 1).sum()),
        false_normal=int((predicted[tumour] == 0).sum()),
        true_normal=int((predicted[normal] == 0).sum()),
        false_tumour=int((predicted[normal] == 1).sum()),
        folds=folds,
        skipped_samples=data.skipped_samples,
        top_genes=tuple(str(gene) for gene in kept[order]),
    )


def format_evaluation(result: EvaluationResult) -> str:
    """Format the cross-validation result with its limitations."""
    return "\n".join(
        [
            "=== GENEPREDICT Tumour vs Normal Expression Model ===",
            f"Method: logistic regression, {result.folds}-fold cross-validation by patient",
            f"Tumour samples: {result.true_tumour} correct, {result.false_normal} missed",
            f"Normal samples: {result.true_normal} correct, {result.false_tumour} missed",
            f"Samples skipped (other types): {result.skipped_samples}",
            f"Sensitivity: {result.sensitivity:.3f}",
            f"Specificity: {result.specificity:.3f}",
            f"Balanced Accuracy: {result.balanced_accuracy:.3f} (guessing scores 0.500)",
            f"Most influential genes: {', '.join(result.top_genes)}",
            "Limitations: one dataset with no independent validation; influential genes "
            "are associations, not proven causes. Not for diagnosis.",
        ]
    )
