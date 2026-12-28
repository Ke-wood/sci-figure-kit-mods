"""Cross-check matrix_stats.analyze against independent statistical libraries."""

from itertools import combinations
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy import stats
from scipy.cluster.hierarchy import leaves_list, linkage
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests


ANALYZE = runpy.run_path(
    str(Path(__file__).resolve().parents[1] / "mods/sci-figure/templates/matrix_stats.py")
)["analyze"]
HEADERS = ["ID", "x", "y", "z"]
ROWS = [
    ["S01", 1.0, 3.0, 7.0],
    ["S02", 1.0, 3.0, 8.0],
    ["S03", 2.0, 2.0, 8.0],
    ["S04", 2.0, 5.0, 9.0],
    ["S05", 3.0, 4.0, 10.0],
    ["S06", 4.0, 6.0, 10.0],
    ["S07", 4.0, 5.0, 11.0],
    ["S08", 5.0, 8.0, 12.0],
    ["S09", 6.0, 7.0, 12.0],
    ["S10", 7.0, 9.0, 13.0],
    ["S11", 8.0, 8.0, 14.0],
    ["S12", 9.0, 10.0, 15.0],
]


def numeric_matrix():
    return np.asarray([row[1:] for row in ROWS], dtype=float)


class MatrixStatsTests(unittest.TestCase):
    def assert_2d_list(self, value, shape):
        self.assertIsInstance(value, list)
        self.assertEqual(len(value), shape[0])
        for row in value:
            self.assertIsInstance(row, list)
            self.assertEqual(len(row), shape[1])
        array = np.asarray(value, dtype=float)
        self.assertTrue(np.isfinite(array).all())
        return array

    def assert_correlations(self, method, reference):
        x = numeric_matrix()
        names = HEADERS[1:]
        expected_pairs = {
            frozenset(pair) for pair in combinations(names, 2)
        }
        result = ANALYZE(method, HEADERS, ROWS)
        self.assertIsInstance(result, dict)
        self.assertIsInstance(result.get("pairs"), list)
        pairs = result["pairs"]
        self.assertEqual(len(pairs), len(expected_pairs))

        observed_pairs = set()
        expected_p = []
        for pair in pairs:
            with self.subTest(method=method, first=pair.get("first"), second=pair.get("second")):
                self.assertIsInstance(pair, dict)
                self.assertTrue(
                    {"first", "second", "r", "p", "q"} <= pair.keys()
                )
                u = names.index(pair["first"])
                v = names.index(pair["second"])
                observed_pairs.add(frozenset((pair["first"], pair["second"])))
                expected = reference(
                    x[:, u], x[:, v], alternative="two-sided"
                )
                np.testing.assert_allclose(
                    pair["r"],
                    expected.statistic,
                    rtol=1e-12,
                    atol=1e-14,
                )
                np.testing.assert_allclose(
                    pair["p"],
                    expected.pvalue,
                    rtol=1e-12,
                    atol=1e-15,
                )
                expected_p.append(float(expected.pvalue))

        self.assertEqual(observed_pairs, expected_pairs)
        expected_q = multipletests(expected_p, method="fdr_bh")[1]
        np.testing.assert_allclose(
            [pair["q"] for pair in pairs],
            expected_q,
            rtol=1e-12,
            atol=1e-15,
        )

    def test_pearson_matches_scipy_and_bh(self):
        self.assert_correlations("pearson", stats.pearsonr)

    def test_spearman_with_ties_matches_scipy_and_bh(self):
        x = numeric_matrix()
        self.assertTrue(
            all(np.unique(column).size < x.shape[0] for column in x.T)
        )
        self.assert_correlations("spearman", stats.spearmanr)

    def test_pca_matches_sklearn_and_sample_standardization(self):
        x = numeric_matrix()
        standardized = (
            (x - x.mean(axis=0)) / x.std(axis=0, ddof=1)
        )
        reference = PCA().fit(standardized)
        result = ANALYZE("pca", HEADERS, ROWS)
        self.assertIsInstance(result, dict)

        scores = self.assert_2d_list(
            result["scores"], (x.shape[0], x.shape[1])
        )
        loadings = self.assert_2d_list(
            result["loadings"], (x.shape[1], x.shape[1])
        )
        ratio = result["variance_ratio"]
        self.assertIsInstance(ratio, list)
        self.assertEqual(len(ratio), x.shape[1])

        np.testing.assert_allclose(
            ratio,
            reference.explained_variance_ratio_,
            rtol=1e-12,
            atol=1e-15,
        )
        np.testing.assert_allclose(
            loadings.T @ loadings,
            np.eye(loadings.shape[1]),
            rtol=1e-12,
            atol=1e-12,
        )

        reference_loadings = reference.components_.T
        signs = np.sign(np.sum(loadings * reference_loadings, axis=0))
        signs[signs == 0.0] = 1.0
        np.testing.assert_allclose(
            loadings,
            reference_loadings * signs,
            rtol=1e-11,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            scores,
            reference.transform(standardized) * signs,
            rtol=1e-11,
            atol=1e-12,
        )

    def test_permutation_and_bootstrap(self):
        result = ANALYZE("spearman", HEADERS, ROWS)
        a = numeric_matrix()
        x,y = [stats.rankdata(col) for col in a.T[:2]]
        x -= x.mean()
        y -= y.mean()
        rng = np.random.default_rng(result["seed"])
        for _ in range(result["bootstrap"]):
            rng.integers(len(x),size=len(x))
        count = sum(abs(x @ rng.permutation(y)) >= abs(x @ y) for _ in range(result["permutations"]))
        self.assertAlmostEqual(result["pairs"][0]["p_perm"],(count+1)/(result["permutations"]+1))
        expected = multipletests([pair["p_perm"] for pair in result["pairs"]],method="fdr_bh")[1]
        np.testing.assert_allclose(expected,[pair["q_perm"] for pair in result["pairs"]])
        rare = [[str(i),int(i==0),i] for i in range(6)]
        result = ANALYZE("spearman",["ID","rare","x"],rare)
        self.assertIsNone(result["pairs"][0]["lower95"])
        self.assertIsNone(ANALYZE("pca",["ID","rare","x"],rare)["lower95"][0])

    def test_cluster_matches_scipy_two_way_linkage(self):
        x = numeric_matrix()
        result = ANALYZE("cluster", HEADERS, ROWS)
        self.assertIsInstance(result, dict)
        z = self.assert_2d_list(result["z"], x.shape)

        standardized = (x - x.mean(axis=0)) / x.std(axis=0, ddof=1)
        np.testing.assert_allclose(z, standardized, rtol=1e-12, atol=1e-12)

        for key, size in (
            ("row_order", x.shape[0]),
            ("col_order", x.shape[1]),
        ):
            order = result[key]
            self.assertIsInstance(order, list)
            self.assertEqual(len(order), size)
            self.assertTrue(all(type(index) is int for index in order))
            self.assertEqual(set(order), set(range(size)))

        row_tree = linkage(
            standardized,
            method="average",
            metric="euclidean",
            optimal_ordering=True,
        )
        col_tree = linkage(
            standardized.T,
            method="average",
            metric="euclidean",
            optimal_ordering=True,
        )
        self.assertEqual(result["row_order"], leaves_list(row_tree).tolist())
        self.assertEqual(result["col_order"], leaves_list(col_tree).tolist())


if __name__ == "__main__":
    unittest.main()
