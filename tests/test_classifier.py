import unittest

import pandas as pd

from ipsc_cm_marker_classifier import (
    HybridMarkerClassifier,
    canonicalize_training_label,
    parse_gene_list,
)


class ClassifierTests(unittest.TestCase):
    def setUp(self):
        self.table = pd.DataFrame(
            [
                {
                    "marker_derived_label": "Cardiomyocyte",
                    "top_gene_symbols": "MYL2;MYL3;TNNC1;ACTC1",
                    "supporting_top_markers": "MYL2;TNNC1",
                },
                {
                    "marker_derived_label": "Cycling/proliferating",
                    "top_gene_symbols": "MKI67;TOP2A;CENPF;BUB1",
                    "supporting_top_markers": "MKI67;TOP2A",
                },
                {
                    "marker_derived_label": "Endothelial/vascular",
                    "top_gene_symbols": "PECAM1;VWF;KDR;CDH5",
                    "supporting_top_markers": "PECAM1;VWF",
                },
            ]
        )
        self.classifier = HybridMarkerClassifier().fit(self.table)

    def test_parse_gene_list_deduplicates_and_uppercases(self):
        self.assertEqual(
            parse_gene_list("myl2, MYL2; tnnt2"),
            ["MYL2", "TNNT2"],
        )

    def test_label_canonicalization(self):
        self.assertEqual(
            canonicalize_training_label(
                "Cycling/proliferating with cardiomyocyte characteristics"
            ),
            "Cycling cardiomyocyte",
        )

    def test_cardiomyocyte_prediction(self):
        prediction = self.classifier.predict(
            ["MYL2", "MYL3", "TNNC1", "ACTC1", "TNNT2"]
        )
        self.assertEqual(prediction.predicted_label, "Cardiomyocyte")

    def test_unknown_gene_is_reported(self):
        prediction = self.classifier.predict(
            ["MYL2", "MYL3", "TNNC1", "NOTAREALGENE"]
        )
        self.assertIn("NOTAREALGENE", prediction.unrecognized_genes)

    def test_input_is_limited_to_twenty_genes(self):
        genes = ["MYL2", "MYL3", "TNNC1"] + [f"UNKNOWN{i}" for i in range(30)]
        prediction = self.classifier.predict(genes)
        self.assertLessEqual(len(prediction.unrecognized_genes), 17)


if __name__ == "__main__":
    unittest.main()
