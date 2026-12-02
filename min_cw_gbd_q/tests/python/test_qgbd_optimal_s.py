"""Regression and independent small-code checks for the Direct-C_S estimator."""
import math
import unittest
from fractions import Fraction
from itertools import combinations

from qgbd_optimal_s import _argmin_logF, _model_table, optimal_s


class OptimalSTest(unittest.TestCase):
    def test_reference_cases(self):
        for args, expected in (
            ((640, 22, 2, 1.0), 13),
            ((32, 10, 3, 1.0), 7),
            ((40, 10, 4, 0.7), 8),
        ):
            with self.subTest(args=args):
                self.assertEqual(optimal_s(*args), expected)

    def test_model_against_all_small_binary_subspaces(self):
        n, k, q, alpha = 7, 3, 2, 0.7
        subspaces = set()
        for a, b, c in combinations(range(1, 1 << n), k):
            nonzero = frozenset((a, b, c, a ^ b, a ^ c, b ^ c, a ^ b ^ c))
            if len(nonzero) == (1 << k) - 1 and 0 not in nonzero:
                subspaces.add(nonzero)

        mean_low_weight = Fraction(0)
        for t_gv in range(1, n + 1):
            mean_low_weight += Fraction(math.comb(n, t_gv) * (2**k - 1), 2**n - 1)
            if mean_low_weight >= 1:
                break
        t = math.ceil(alpha * t_gv)
        table = _model_table(n, k, q, alpha)
        self.assertEqual((table['d_gv'], table['t']), (t_gv, t))
        feasible = range(1, min(k - 1, n - t - 1) + 1)
        self.assertEqual(list(table['rows']), list(feasible))
        costs = {}
        for s in feasible:
            coord_mask = (1 << s) - 1
            ell_sum = ell_sq_sum = size_sum = hits_sum = 0
            for code in subspaces:
                shortened = [w for w in code if not w & coord_mask]
                ell = (len(shortened) + 1).bit_length() - 1
                ell_sum += ell
                ell_sq_sum += ell**2
                size_sum += len(shortened)
                hits_sum += sum(w.bit_count() <= t for w in shortened)
            count = len(subspaces)
            prep = k*s + k*s*min(k, s) + 2*n*(k*ell_sum + ell_sq_sum)/count
            enum = 2*n*size_sum/count
            p = -math.expm1(-hits_sum/count)
            costs[s] = (prep + enum) / p
            self.assertAlmostEqual(table['rows'][s]['logF'], math.log(costs[s]), places=12)
        self.assertEqual(optimal_s(n, k, q, alpha), min(costs, key=costs.get))

    def test_tie_uses_smallest_s(self):
        self.assertEqual(_argmin_logF({2: {'logF': 3.0}, 1: {'logF': 3.0 + 1e-13}}), 1)

    def test_invalid_input_or_empty_domain(self):
        for args in (
            (7, 3, 6, 1.0), (7, 7, 2, 1.0), (7, 3, 2, 0.0),
            (7, 3, 2, math.inf), (7, 1, 2, 1.0), (7, 3, 2, 99.0),
        ):
            with self.subTest(args=args), self.assertRaises(ValueError):
                optimal_s(*args)


if __name__ == '__main__':
    unittest.main()
