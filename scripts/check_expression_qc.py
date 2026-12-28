"""Check expression QC selection, normalization, scaling, and sample correlation."""

from pathlib import Path
import runpy
import unittest

import numpy as np


ANALYZE = runpy.run_path(
    str(
        Path(__file__).resolve().parents[1]
        / "mods/sci-figure/templates/expression_qc_stats.py"
    )
)["analyze"]
FACTORS = np.array([1.0, 4.0, 0.5, 2.0])
SAMPLES = [
    ["S1", "A", FACTORS[0]],
    ["S2", "A", FACTORS[1]],
    ["S3", "B", FACTORS[2]],
    ["S4", "B", FACTORS[3]],
]
ROWS = [
    ["U_second", 1.2, 0.025, "tested", 10, 40, 60, 200],
    ["D_first", -2.4, 0.002, "tested", 200, 100, 20, 10],
    ["low_fc", 0.7, 0.001, "tested", 15, 60, 30, 80],
    ["U_third", 1.8, 0.041, "tested", 5, 20, 90, 40],
    ["D_second", -1.3, 0.012, "tested", 80, 160, 10, 30],
    ["flat", 0.0, 0.9, "tested", 12, 48, 6, 24],
    ["U_first", 2.5, 0.006, "tested", 10, 16, 50, 90],
    ["excluded", -4.0, 0.0, "low_expression", 40, 100, 15, 70],
    ["D_third", -3.0, 0.047, "tested", 30, 120, 5, 20],
    ["high_q", 3.0, 0.06, "tested", 25, 20, 70, 60],
]


def normalized(rows,engine):
    counts = np.asarray([row[4:] for row in rows], dtype=float)
    if engine=="limma":
        return counts
    if engine=="DESeq2":
        return np.log2(counts / FACTORS + 1.0)
    lib = np.asarray([r[4:] for r in ROWS if r[3]=="tested"]).sum(axis=0)*FACTORS
    if engine=="edgeR QL":
        return np.log2(1+counts*1e6/lib)
    return np.log2((counts+.5)*1e6/(lib+1))


class ExpressionQcTests(unittest.TestCase):
    def test_orders_and_pca_are_independent_of_direction(self):
        from scipy.cluster.hierarchy import linkage,leaves_list
        both = ANALYZE(ROWS,SAMPLES,"DESeq2",5,"Both")
        up = ANALYZE(ROWS,SAMPLES,"DESeq2",3,"Up")
        np.testing.assert_allclose(up["scores"],both["scores"])
        data = normalized([r for r in ROWS if r[3]=="tested"],"DESeq2")
        centered = data-data.mean(axis=1,keepdims=True)
        eigen = np.linalg.svd(centered,compute_uv=False)**2
        np.testing.assert_allclose([both["summary"]["PC1"],both["summary"]["PC2"]],
                                   eigen[:2]/sum(eigen))
        for key,x in [("row",np.array(both["z"])),("col",np.array(both["z"]).T)]:
            expected = leaves_list(linkage(x,method="average",optimal_ordering=True))
            np.testing.assert_equal(expected,both[key+"_order"])
        no_hits = ANALYZE([[r[0],0.,1.,*r[3:]] for r in ROWS],SAMPLES,"DESeq2",5,"Both")
        self.assertFalse(no_hits["genes"])
        np.testing.assert_allclose(no_hits["correlation"],both["correlation"])

    def test_selection_and_matrices(self):
        lookup = {row[0]: row for row in ROWS}
        tested = [row for row in ROWS if row[3]=="tested"]
        cases = [
            ("DESeq2", "Up", ["U_first", "U_second"]),
            ("edgeR QL","Both",["D_first","U_first"]),
            ("limma", "Down", ["D_first", "D_second"]),
            ("limma-voom", "Both", ["D_first", "U_first"]),
        ]

        for engine, direction, expected_genes in cases:
            with self.subTest(engine=engine, direction=direction):
                result = ANALYZE(ROWS, SAMPLES, engine, 2, direction)
                self.assertIsInstance(result["genes"], list)
                self.assertEqual(result["genes"], expected_genes)

                matrix = normalized(tested,engine)
                expected_correlation = np.corrcoef(matrix[np.ptp(matrix,axis=1)>0].T)
                expected_values = normalized([lookup[g] for g in expected_genes],engine)
                expected_z = (
                    expected_values - expected_values.mean(axis=1, keepdims=True)
                ) / expected_values.std(axis=1, ddof=1, keepdims=True)
                values = np.asarray(result["values"], dtype=float)
                z = np.asarray(result["z"], dtype=float)
                correlation = np.asarray(result["correlation"], dtype=float)

                self.assertEqual(values.shape, (2, len(SAMPLES)))
                self.assertEqual(z.shape, values.shape)
                self.assertEqual(correlation.shape, (len(SAMPLES), len(SAMPLES)))
                np.testing.assert_allclose(values, expected_values, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(z, expected_z, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(
                    correlation, expected_correlation, rtol=1e-12, atol=1e-12
                )


if __name__ == "__main__":
    unittest.main()
