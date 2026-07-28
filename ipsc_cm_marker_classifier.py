#!/usr/bin/env python3
"""
Hybrid marker-based cell-state classifier for iPSC-CM single-cell clusters.

Inputs
------
1. Supplementary Table S3 CSV containing:
   - marker_derived_label
   - top_gene_symbols (semicolon-delimited)
   - supporting_top_markers (semicolon-delimited; optional)
2. A user-supplied list of up to 20 ranked gene symbols.

Model
-----
The classifier combines:
A. dataset-derived marker weights learned from Supplementary Table S3;
B. transparent, reference-informed marker priors for major cardiac and
   alternative-lineage states;
C. penalties for genes that occur across many labels;
D. ranked-marker weighting, so earlier input genes contribute more.

The script also performs leave-one-cluster-out cross-validation on Table S3.
This benchmarks reproducibility against the manuscript's existing annotations
without changing those annotations.

References informing the biological categories
-----------------------------------------------
Churko et al. 2018, Nature Communications 9:4906.
Friedman et al. 2018, Cell Stem Cell 23:586-598.e8.
Asp et al. 2019, Cell 179:1647-1660.e19.
Barnett et al. 2024, Nature Medicine 30:3468-3481.

Important
---------
The marker priors below are an explicit implementation choice informed by the
cited literature and the marker evidence in Table S3. They are not downloaded
verbatim from the papers. The full marker dictionary is visible and editable.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Set, Tuple

import pandas as pd

__version__ = "0.1.0"


# ---------------------------------------------------------------------------
# Canonical output labels. Existing Table S3 labels are mapped to these labels
# without changing the underlying manuscript annotations.
# ---------------------------------------------------------------------------

CANONICAL_LABELS = [
    "Cardiomyocyte",
    "Cycling cardiomyocyte",
    "Cycling/proliferating",
    "Mesenchymal/stromal",
    "Endothelial/vascular",
    "Smooth muscle/pericyte-like",
    "Neural/neuroectodermal",
    "Epithelial-like",
    "Hepatic/visceral endoderm-like",
    "Melanocytic/retinal-like",
    "Inflammatory/stress-associated",
    "Unresolved",
]


def canonicalize_training_label(label: str) -> str:
    """Map the existing Table S3 labels to classifier output categories."""
    x = str(label).strip().lower()

    # Combined cycling + cardiac label must be checked before generic cycling.
    if "cycling/proliferating with cardiomyocyte" in x:
        return "Cycling cardiomyocyte"
    if "cardiomyocyte" in x:
        return "Cardiomyocyte"
    if "cycling/proliferating" in x:
        return "Cycling/proliferating"
    if "mesenchymal/stromal" in x:
        return "Mesenchymal/stromal"
    if "endothelial/vascular" in x:
        return "Endothelial/vascular"
    if "smooth muscle/pericyte-like" in x:
        return "Smooth muscle/pericyte-like"
    if "neural/neuroectodermal" in x:
        return "Neural/neuroectodermal"
    if "epithelial-like" in x:
        return "Epithelial-like"
    if "hepatic/visceral endoderm-like" in x:
        return "Hepatic/visceral endoderm-like"
    if "melanocytic/retinal-like" in x:
        return "Melanocytic/retinal-like"
    if "inflammatory/stress-associated" in x:
        return "Inflammatory/stress-associated"
    return "Unresolved"


# ---------------------------------------------------------------------------
# Transparent reference-informed marker priors.
#
# These priors are deliberately compact. Dataset-derived weights from Table S3
# remain the main evidence. Users should version-control any edits.
# ---------------------------------------------------------------------------

REFERENCE_MARKERS: Dict[str, Set[str]] = {
    "Cardiomyocyte": {
        "ACTC1", "BAG3", "CSRP3", "DES", "HAND1", "HOPX", "LMOD2", "MB",
        "MYH6", "MYH7", "MYL2", "MYL3", "MYL4", "MYOZ2", "NKX2-5",
        "PLN", "RYR2", "SLC8A1", "TCAP", "TNNC1", "TNNI1", "TNNI3",
        "TNNT2", "XIRP1"
    },
    "Cycling/proliferating": {
        "ASPM", "AURKB", "BUB1", "BUB1B", "CCNA2", "CCNB1", "CCNB2",
        "CDC20", "CDCA3", "CDK1", "CENPF", "DEPDC1", "HMGB2", "KIF11",
        "KIF20A", "MKI67", "NDC80", "NUSAP1", "PBK", "SMC4", "TOP2A",
        "TPX2", "UBE2C"
    },
    "Mesenchymal/stromal": {
        "BGN", "COL1A1", "COL1A2", "COL3A1", "COL6A1", "COL6A2",
        "COL6A3", "DCN", "DLK1", "DNM3OS", "FBLN1", "FLRT2", "IGF2",
        "LUM", "PDGFRA", "POSTN", "PRRX1", "SPARC"
    },
    "Endothelial/vascular": {
        "ADGRF5", "CD34", "CDH5", "CD93", "EGFL7", "EMCN", "ENG",
        "EPAS1", "ESAM", "FLT1", "GNG11", "KDR", "KLF2", "PECAM1",
        "RAMP2", "RGCC", "TFPI", "VWF"
    },
    "Smooth muscle/pericyte-like": {
        "ACTA2", "ACTG2", "CSPG4", "DES", "MCAM", "MYH11", "MYLK",
        "NOTCH3", "PDGFRB", "RGS5", "TAGLN"
    },
    "Neural/neuroectodermal": {
        "CALB1", "DCX", "ELAVL3", "ELAVL4", "LMX1A", "NEFM", "NEFL",
        "PAX6", "PRPH", "RIMS1", "SLC17A6", "SOX2", "STMN2", "TUBB3",
        "WNT1", "ZIC1", "ZIC2"
    },
    "Epithelial-like": {
        "CLDN4", "CLDN6", "CLDN7", "EPCAM", "GABRP", "ITGB6", "KRT8",
        "KRT18", "KRT19", "TACSTD2", "TFAP2A", "VTCN1"
    },
    "Hepatic/visceral endoderm-like": {
        "AFP", "ALB", "AMBP", "APOA1", "APOA2", "APOH", "FGB", "FGG",
        "ITIH2", "SERPINA1", "TTR"
    },
    "Melanocytic/retinal-like": {
        "DAPL1", "DCT", "MITF", "MLANA", "PAX6", "PMEL", "RPE65",
        "SIX3", "SIX6", "TYR", "TYRP1"
    },
    "Inflammatory/stress-associated": {
        "AIF1", "ATF3", "CARD16", "CXCL1", "CXCL2", "CXCL6", "DDIT3",
        "FOS", "FOSB", "HBEGF", "HSPA1A", "HSPA1B", "IL1B", "JUN",
        "JUNB", "NFKBIA", "OLR1"
    },
}

CARDIAC_MARKERS = REFERENCE_MARKERS["Cardiomyocyte"]
CYCLING_MARKERS = REFERENCE_MARKERS["Cycling/proliferating"]

# Genes that commonly indicate low-information or technical profiles.
LOW_INFORMATION_GENES = {
    "MALAT1", "TPT1", "B2M"
}
LOW_INFORMATION_PREFIXES = ("RPL", "RPS", "MT-")


def parse_gene_list(value: object) -> List[str]:
    """Parse semicolon-, comma-, whitespace-, or newline-delimited genes."""
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return []
    genes = re.split(r"[;,\s|]+", str(value).strip())
    output: List[str] = []
    seen: Set[str] = set()
    for gene in genes:
        gene = gene.strip().upper()
        if not gene or gene == "NAN":
            continue
        if gene not in seen:
            seen.add(gene)
            output.append(gene)
    return output


def is_low_information_gene(gene: str) -> bool:
    return gene in LOW_INFORMATION_GENES or gene.startswith(LOW_INFORMATION_PREFIXES)


@dataclass
class Prediction:
    predicted_label: str
    confidence: str
    score: float
    runner_up: str
    runner_up_score: float
    margin: float
    matched_genes: List[str]
    supporting_evidence: Dict[str, List[str]]
    ranked_scores: List[Tuple[str, float]]
    warnings: List[str]
    unrecognized_genes: List[str]


class HybridMarkerClassifier:
    """Reference-informed, Table-S3-benchmarked marker classifier."""

    def __init__(
        self,
        reference_weight: float = 1.0,
        supporting_marker_multiplier: float = 2.0,
        unresolved_threshold: float = 1.8,
        margin_threshold: float = 0.12,
    ) -> None:
        self.reference_weight = reference_weight
        self.supporting_marker_multiplier = supporting_marker_multiplier
        self.unresolved_threshold = unresolved_threshold
        self.margin_threshold = margin_threshold

        self.label_gene_weight: Dict[str, Dict[str, float]] = {}
        self.idf: Dict[str, float] = {}
        self.training_rows: int = 0

    def fit(self, table: pd.DataFrame) -> "HybridMarkerClassifier":
        required = {"marker_derived_label", "top_gene_symbols"}
        missing = required - set(table.columns)
        if missing:
            raise ValueError(f"Table S3 is missing required columns: {sorted(missing)}")

        label_gene_counts: Dict[str, Counter] = defaultdict(Counter)
        label_cluster_counts: Counter = Counter()
        gene_labels: Dict[str, Set[str]] = defaultdict(set)

        used_rows = 0
        for _, row in table.iterrows():
            label = canonicalize_training_label(row["marker_derived_label"])
            if label == "Unresolved":
                continue

            top_genes = parse_gene_list(row.get("top_gene_symbols"))
            supporting = set(parse_gene_list(row.get("supporting_top_markers")))
            if not top_genes:
                continue

            used_rows += 1
            label_cluster_counts[label] += 1

            # Rank weights decline smoothly from the first to later markers.
            for rank, gene in enumerate(top_genes, start=1):
                rank_weight = 1.0 / math.sqrt(rank)
                if gene in supporting:
                    rank_weight *= self.supporting_marker_multiplier
                label_gene_counts[label][gene] += rank_weight
                gene_labels[gene].add(label)

        if used_rows == 0:
            raise ValueError("No usable labeled clusters were found in Table S3.")

        n_labels = max(1, len(label_gene_counts))
        self.idf = {
            gene: math.log((1 + n_labels) / (1 + len(labels))) + 1.0
            for gene, labels in gene_labels.items()
        }

        self.label_gene_weight = {}
        for label, counts in label_gene_counts.items():
            denom = math.sqrt(max(1, label_cluster_counts[label]))
            weights = {
                gene: (value / denom) * self.idf.get(gene, 1.0)
                for gene, value in counts.items()
            }
            self.label_gene_weight[label] = weights

        self.training_rows = used_rows
        return self

    def _score_label(
        self, genes: Sequence[str], label: str
    ) -> Tuple[float, List[str], List[str]]:
        dataset_weights = self.label_gene_weight.get(label, {})
        ref_markers = REFERENCE_MARKERS.get(label, set())

        dataset_hits: List[str] = []
        reference_hits: List[str] = []
        score = 0.0

        for rank, gene in enumerate(genes, start=1):
            input_rank_weight = 1.0 / math.sqrt(rank)

            if gene in dataset_weights:
                score += input_rank_weight * dataset_weights[gene]
                dataset_hits.append(gene)

            if gene in ref_markers:
                score += input_rank_weight * self.reference_weight
                reference_hits.append(gene)

        return score, dataset_hits, reference_hits

    def predict(self, genes: Sequence[str]) -> Prediction:
        genes = parse_gene_list(";".join(genes))
        if not genes:
            raise ValueError("No valid gene symbols were supplied.")
        if len(genes) > 20:
            genes = genes[:20]

        scores: Dict[str, float] = {}
        evidence: Dict[str, List[str]] = {}
        matched: Set[str] = set()

        known_dataset_genes: Set[str] = set()
        for weights in self.label_gene_weight.values():
            known_dataset_genes.update(weights)
        known_reference_genes: Set[str] = set().union(*REFERENCE_MARKERS.values())
        unrecognized_genes = [
            gene for gene in genes
            if gene not in known_dataset_genes and gene not in known_reference_genes
        ]

        base_labels = [
            label for label in CANONICAL_LABELS
            if label not in {"Cycling cardiomyocyte", "Unresolved"}
        ]

        for label in base_labels:
            score, dataset_hits, reference_hits = self._score_label(genes, label)
            scores[label] = score
            combined = list(dict.fromkeys(dataset_hits + reference_hits))
            evidence[label] = combined
            matched.update(combined)

        # Composite cycling-cardiomyocyte score requires evidence for both axes.
        cardiac_score = scores.get("Cardiomyocyte", 0.0)
        cycling_score = scores.get("Cycling/proliferating", 0.0)
        cardiac_hits = set(evidence.get("Cardiomyocyte", []))
        cycling_hits = set(evidence.get("Cycling/proliferating", []))

        if cardiac_hits and cycling_hits:
            # Harmonic mean rewards balance and prevents one program dominating.
            composite = (
                2.0 * cardiac_score * cycling_score /
                max(1e-9, cardiac_score + cycling_score)
            )
            # Small bonus when both programs have multiple supporting genes.
            composite += 0.25 * min(len(cardiac_hits), len(cycling_hits))
        else:
            composite = 0.0

        scores["Cycling cardiomyocyte"] = composite
        evidence["Cycling cardiomyocyte"] = list(
            dict.fromkeys(
                evidence.get("Cardiomyocyte", []) +
                evidence.get("Cycling/proliferating", [])
            )
        )

        ranked = sorted(scores.items(), key=lambda x: x[1], reverse=True)
        top_label, top_score = ranked[0]
        runner_label, runner_score = ranked[1]
        margin = (top_score - runner_score) / max(abs(top_score), 1e-9)

        warnings: List[str] = []
        low_info_count = sum(is_low_information_gene(g) for g in genes)
        informative_count = len(genes) - low_info_count

        if low_info_count >= max(5, len(genes) // 2):
            warnings.append(
                "At least half of the supplied genes are ribosomal, mitochondrial, "
                "or otherwise low-information markers."
            )

        # Avoid false cycling-cardiomyocyte calls from only one hit per program.
        if top_label == "Cycling cardiomyocyte":
            n_card = len(set(genes) & CARDIAC_MARKERS)
            n_cycle = len(set(genes) & CYCLING_MARKERS)
            if n_card < 2 or n_cycle < 2:
                top_label = (
                    "Cardiomyocyte" if cardiac_score >= cycling_score
                    else "Cycling/proliferating"
                )
                top_score = scores[top_label]
                ranked = sorted(scores.items(), key=lambda x: x[1], reverse=True)
                runner_label, runner_score = next(
                    (lab, val) for lab, val in ranked if lab != top_label
                )
                margin = (top_score - runner_score) / max(abs(top_score), 1e-9)
                warnings.append(
                    "Cycling cardiomyocyte required at least 2 cardiac and "
                    "2 cycling reference-marker hits."
                )

        if (
            top_score < self.unresolved_threshold
            or margin < self.margin_threshold
            or informative_count < 3
        ):
            predicted = "Unresolved"
        else:
            predicted = top_label

        if predicted == "Unresolved":
            confidence = "low"
        elif margin >= 0.40 and top_score >= 5.0:
            confidence = "high"
        elif margin >= 0.20 and top_score >= 3.0:
            confidence = "moderate"
        else:
            confidence = "low"

        return Prediction(
            predicted_label=predicted,
            confidence=confidence,
            score=round(float(top_score), 4),
            runner_up=runner_label,
            runner_up_score=round(float(runner_score), 4),
            margin=round(float(margin), 4),
            matched_genes=sorted(matched),
            supporting_evidence={
                label: genes_
                for label, genes_ in evidence.items()
                if genes_
            },
            ranked_scores=[
                (label, round(float(score), 4))
                for label, score in ranked
            ],
            warnings=warnings,
            unrecognized_genes=unrecognized_genes,
        )


def leave_one_out_benchmark(
    table: pd.DataFrame,
    classifier_kwargs: Mapping[str, float] | None = None
) -> pd.DataFrame:
    """
    Leave one cluster out, train on all remaining clusters, and predict the
    held-out cluster from its ranked top genes.

    This avoids evaluating a cluster with marker weights learned from itself.
    """
    classifier_kwargs = dict(classifier_kwargs or {})
    rows = []

    eligible_indices = [
        idx for idx, row in table.iterrows()
        if canonicalize_training_label(row["marker_derived_label"]) != "Unresolved"
        and parse_gene_list(row.get("top_gene_symbols"))
    ]

    for idx in eligible_indices:
        train = table.drop(index=idx)
        test = table.loc[idx]
        clf = HybridMarkerClassifier(**classifier_kwargs).fit(train)
        genes = parse_gene_list(test.get("top_gene_symbols"))[:20]
        pred = clf.predict(genes)
        true_label = canonicalize_training_label(test["marker_derived_label"])

        rows.append({
            "row_index": idx,
            "sample_id": test.get("sample_id"),
            "matrix_level": test.get("matrix_level"),
            "cluster": test.get("cluster"),
            "true_label": true_label,
            "predicted_label": pred.predicted_label,
            "confidence": pred.confidence,
            "score": pred.score,
            "runner_up": pred.runner_up,
            "margin": pred.margin,
            "correct": pred.predicted_label == true_label,
        })

    return pd.DataFrame(rows)


def print_benchmark_summary(results: pd.DataFrame) -> None:
    if results.empty:
        print("No eligible rows were available for benchmarking.")
        return

    exact_accuracy = results["correct"].mean()
    resolved = results["predicted_label"] != "Unresolved"
    coverage = resolved.mean()
    resolved_accuracy = (
        (results.loc[resolved, "predicted_label"] ==
         results.loc[resolved, "true_label"]).mean()
        if resolved.any() else float("nan")
    )

    print("\nLeave-one-cluster-out benchmark")
    print("--------------------------------")
    print(f"Clusters evaluated: {len(results)}")
    print(f"Exact accuracy, counting unresolved as incorrect: {exact_accuracy:.3f}")
    print(f"Resolved prediction coverage: {coverage:.3f}")
    print(f"Accuracy among resolved predictions: {resolved_accuracy:.3f}")

    by_label = (
        results.assign(resolved=resolved)
        .groupby("true_label", dropna=False)
        .agg(
            n=("true_label", "size"),
            exact_accuracy=("correct", "mean"),
            resolved_fraction=("resolved", "mean"),
        )
        .sort_values("n", ascending=False)
    )
    print("\nPerformance by existing Table S3 label")
    print(by_label.to_string(float_format=lambda x: f"{x:.3f}"))


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Classify a cluster from up to 20 ranked gene markers using "
            "reference-informed priors and Supplementary Table S3."
        )
    )
    parser.add_argument(
        "--table",
        required=True,
        help="Path to Supplementary Table S3 CSV."
    )
    parser.add_argument(
        "--genes",
        nargs="*",
        help=(
            "Ranked gene symbols. You may provide space-separated genes or "
            "one quoted comma/semicolon-delimited string."
        )
    )
    parser.add_argument(
        "--genes-file",
        help="Optional text file containing ranked gene symbols."
    )
    parser.add_argument(
        "--benchmark",
        action="store_true",
        help="Run leave-one-cluster-out benchmarking."
    )
    parser.add_argument(
        "--benchmark-output",
        help="Optional CSV path for row-level benchmark results."
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {__version__}",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print a prediction as JSON."
    )
    return parser


def main() -> int:
    parser = build_arg_parser()
    args = parser.parse_args()

    table_path = Path(args.table)
    if not table_path.exists():
        parser.error(f"Table not found: {table_path}")

    table = pd.read_csv(table_path)
    clf = HybridMarkerClassifier().fit(table)

    if args.benchmark:
        benchmark = leave_one_out_benchmark(table)
        print_benchmark_summary(benchmark)
        if args.benchmark_output:
            benchmark.to_csv(args.benchmark_output, index=False)
            print(f"\nSaved benchmark rows to: {args.benchmark_output}")

    gene_text_parts: List[str] = []
    if args.genes:
        gene_text_parts.extend(args.genes)
    if args.genes_file:
        gene_text_parts.append(Path(args.genes_file).read_text(encoding="utf-8"))

    if gene_text_parts:
        genes = parse_gene_list(" ".join(gene_text_parts))[:20]
        prediction = clf.predict(genes)

        if args.json:
            print(json.dumps(asdict(prediction), indent=2))
        else:
            print("\nPrediction")
            print("----------")
            print(f"Input genes ({len(genes)}): {'; '.join(genes)}")
            print(f"Cell type/state: {prediction.predicted_label}")
            print(f"Confidence: {prediction.confidence}")
            print(f"Score: {prediction.score}")
            print(
                f"Runner-up: {prediction.runner_up} "
                f"({prediction.runner_up_score})"
            )
            print(f"Relative margin: {prediction.margin}")
            print("\nRanked scores:")
            for label, score in prediction.ranked_scores:
                print(f"  {label}: {score}")
            print("\nSupporting evidence:")
            for label, hits in prediction.supporting_evidence.items():
                print(f"  {label}: {'; '.join(hits)}")
            if prediction.unrecognized_genes:
                print(
                    "\nUnrecognized input genes: "
                    + ", ".join(prediction.unrecognized_genes)
                )
            for warning in prediction.warnings:
                print(f"\nWarning: {warning}")

    if not args.benchmark and not gene_text_parts:
        print(
            "Model fitted successfully. Provide --genes, --genes-file, "
            "and/or --benchmark."
        )

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
