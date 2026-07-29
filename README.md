# iPSC-CM Marker-Based Cell-Type Classifier

A transparent Python classifier for assigning biological states to single-cell clusters from induced pluripotent stem cell-derived cardiomyocyte experiments using up to 20 ranked gene markers.

The classifier combines dataset-derived evidence learned from an annotated Supplementary Table S3 with explicit reference-informed marker sets, rank-based weighting, and an `Unresolved` category for weak or conflicting evidence.

## Supported biological states

- Cardiomyocyte
- Cycling cardiomyocyte
- Cycling/proliferating
- Mesenchymal/stromal
- Endothelial/vascular
- Smooth muscle/pericyte-like
- Neural/neuroectodermal
- Epithelial-like
- Hepatic/visceral endoderm-like
- Melanocytic/retinal-like
- Inflammatory/stress-associated
- Unresolved

## Installation

Python 3.9 or later is required.

```bash
python -m pip install -r requirements.txt
```

## Required annotation table

The classifier requires a CSV containing these columns:

- `marker_derived_label`
- `top_gene_symbols`

The optional `supporting_top_markers` column adds weight to markers that directly supported the original annotation.

The associated Supplementary Table S3 was not included in the supplied repository materials. Place an authorized copy at:

```text
data/Supplementary_Table3_marker_derived_cluster_annotations.csv
```

Do not redistribute the table unless its publication or data license permits redistribution.

## Classify a cluster

List genes from strongest to weakest marker:

```bash
python ipsc_cm_marker_classifier.py \
  --table data/Supplementary_Table3_marker_derived_cluster_annotations.csv \
  --genes MYL2 MYL3 TNNC1 ACTC1 TOP2A MKI67 CENPF BUB1 KIF20A LMOD2
```

For transcript-level clusters, convert Ensembl transcript identifiers to parent gene symbols first. If several transcripts map to the same gene, include that gene only once.

## Read markers from a file

```bash
python ipsc_cm_marker_classifier.py \
  --table data/Supplementary_Table3_marker_derived_cluster_annotations.csv \
  --genes-file examples/marker_list.txt
```

The file may use spaces, commas, semicolons, or new lines as separators.

## JSON output

```bash
python ipsc_cm_marker_classifier.py \
  --table data/Supplementary_Table3_marker_derived_cluster_annotations.csv \
  --genes MYL2 MYL3 TNNC1 ACTC1 \
  --json
```

## Unknown genes

Unknown genes do not cause an error.

A gene can still contribute if it is present in a reference-informed marker set. A gene found in neither the annotation table nor the reference marker sets receives no weight. The command-line output and JSON output report such genes in `unrecognized_genes`.

## Benchmarking

Run leave-one-cluster-out cross-validation:

```bash
python ipsc_cm_marker_classifier.py \
  --table data/Supplementary_Table3_marker_derived_cluster_annotations.csv \
  --benchmark \
  --benchmark-output benchmarks/ipsc_cm_classifier_benchmark.csv
```

The supplied benchmark contains **254 clusters**:

| Metric | Result |
|---|---:|
| Overall exact accuracy | 82.7% |
| Resolved-prediction coverage | 90.6% |
| Accuracy among resolved predictions | 91.3% |

These results apply to the development-associated iPSC-CM dataset used for the benchmark and should not be interpreted as universal cell-typing performance.

## Interpretation

Predictions should be interpreted together with supporting genes, confidence, runner-up label, score margin, and experimental context. The classifier standardizes marker-based annotation; it does not replace expression-level quality control, differential-expression analysis, or expert biological review.

## Tests

```bash
python -m unittest discover -s tests -v
```

## References

- Churko JM, Garg P, Treutlein B, et al. Defining human cardiac transcription factor hierarchies using integrated single-cell heterogeneity analysis. *Nature Communications*. 2018;9:4906.
- Friedman CE, Nguyen Q, Lukowski SW, et al. Single-cell transcriptomic analysis of cardiac differentiation from human PSCs reveals HOPX-dependent cardiomyocyte maturation. *Cell Stem Cell*. 2018;23:586–598.e8.
- Asp M, Giacomello S, Larsson L, et al. A spatiotemporal organ-wide gene expression and cell atlas of the developing human heart. *Cell*. 2019;179:1647–1660.e19.
- Barnett SN, Cujba AM, Yang KC, et al. Human vascular cell atlas reveals vascular cell diversity and disease-associated states. 2024.

## Citation

Citation metadata for this work is provided in `CITATION.cff`. When applicable, also cite the associated manuscript and the biological reference studies above.

## License

The software is released under the MIT License. Data and manuscript supplements may have separate terms.
