import random
import unittest
from fractions import Fraction as F
from itertools import combinations, permutations

from orthoconvex.core import (
    brute_lines, dp_fast, dp_naive, envelope_query, max_empty_rectangle,
    oracle, polygon_stats, single_point_formula, upper_envelope,
)


def rand_points(rng, n, size=60):
    xs = rng.sample(range(1, size), n)
    ys = rng.sample(range(1, size), n)
    return list(zip(xs, ys))


class TestOptimum(unittest.TestCase):
    def test_no_points_full_rectangle(self):
        self.assertEqual(dp_naive([], 3, 5)[0], F(15))
        self.assertEqual(dp_fast([], 3, 5), F(15))
        self.assertEqual(oracle([], 3, 5), F(15))

    def test_single_center_point(self):
        pts = [(F(1, 2), F(1, 2))]
        self.assertEqual(dp_naive(pts, 1, 1)[0], F(3, 4))
        self.assertEqual(dp_fast(pts, 1, 1), F(3, 4))

    def test_single_point_formula_grid(self):
        for i in range(1, 10):
            for j in range(1, 10):
                pts = [(F(i, 10), F(j, 10))]
                self.assertEqual(dp_fast(pts, 1, 1),
                                 single_point_formula(F(i, 10), F(j, 10), 1, 1))

    def test_oracle_all_subsets_2x2(self):
        pts_all = [(x, y) for x in (1, 2) for y in (1, 2)]
        for r in range(5):
            for sub in combinations(pts_all, r):
                pts = list(sub)
                self.assertEqual(dp_naive(pts, 3, 3)[0], oracle(pts, 3, 3))
                self.assertEqual(dp_fast(pts, 3, 3), oracle(pts, 3, 3))

    def test_oracle_permutations_n3(self):
        for p in permutations([1, 2, 3]):
            pts = [(i + 1, p[i]) for i in range(3)]
            self.assertEqual(dp_fast(pts, 4, 4), oracle(pts, 4, 4))
            self.assertEqual(dp_naive(pts, 4, 4)[0], oracle(pts, 4, 4))

    def test_fast_equals_naive_random(self):
        rng = random.Random(11)
        for n in (2, 4, 6, 8):
            for _ in range(15):
                pts = rand_points(rng, n)
                self.assertEqual(dp_fast(pts, 60, 60), dp_naive(pts, 60, 60)[0])

    def test_refined_grid_same_area(self):
        rng = random.Random(12)
        for n in (3, 5, 7):
            for _ in range(10):
                pts = rand_points(rng, n, 50)
                self.assertEqual(dp_fast(pts, 50, 50, refine=True),
                                 dp_fast(pts, 50, 50))

    def test_area_never_exceeds_rectangle(self):
        rng = random.Random(13)
        for _ in range(30):
            pts = rand_points(rng, 6)
            self.assertLessEqual(dp_fast(pts, 60, 60), F(3600))

    def test_adding_point_never_helps(self):
        rng = random.Random(14)
        for _ in range(20):
            pts = rand_points(rng, 7)
            full = dp_fast(pts, 60, 60)
            for k in range(7):
                self.assertGreaterEqual(
                    dp_fast(pts[:k] + pts[k + 1:], 60, 60), full)

    def test_symmetry_reflect_and_transpose(self):
        rng = random.Random(15)
        for _ in range(15):
            pts = rand_points(rng, 6)
            a = dp_fast(pts, 60, 60)
            self.assertEqual(dp_fast([(60 - x, y) for x, y in pts], 60, 60), a)
            self.assertEqual(dp_fast([(y, x) for x, y in pts], 60, 60), a)

    def test_scale_invariance(self):
        pts = [(1, 3), (3, 1), (4, 5)]
        a = dp_fast(pts, 6, 6)
        b = dp_fast([(2 * x, 2 * y) for x, y in pts], 12, 12)
        self.assertEqual(b, 4 * a)

    def test_rectangle_and_skyline_not_better(self):
        rng = random.Random(16)
        for _ in range(20):
            pts = rand_points(rng, 6)
            a = dp_fast(pts, 60, 60)
            self.assertGreaterEqual(a, max_empty_rectangle(pts, 60, 60))
            self.assertGreaterEqual(a, dp_naive(pts, 60, 60, skyline=True)[0])

    def test_overlap_requirement_not_better(self):
        rng = random.Random(17)
        for _ in range(20):
            pts = rand_points(rng, 6, 30)
            self.assertGreaterEqual(
                dp_naive(pts, 30, 30)[0],
                dp_naive(pts, 30, 30, require_overlap=True)[0])

    def test_duplicate_x_coordinate(self):
        pts = [(2, 1), (2, 4), (5, 3)]
        self.assertEqual(dp_fast(pts, 7, 7), dp_naive(pts, 7, 7)[0])
        self.assertEqual(dp_fast(pts, 7, 7), oracle(pts, 7, 7))

    def test_point_on_boundary_ignored(self):
        base = [(2, 2), (4, 5)]
        with_edge = base + [(0, 3), (6, 6)]
        self.assertEqual(dp_fast(with_edge, 6, 6), dp_fast(base, 6, 6))

    def test_reconstruction_area_matches(self):
        rng = random.Random(18)
        for _ in range(15):
            pts = rand_points(rng, 6)
            area, cols = dp_naive(pts, 60, 60)
            from orthoconvex.core import col_area, compress
            xs, ys = compress(pts, 60, 60)
            total = sum(col_area(xs, ys, i, c[0], c[1])
                        for i, c in enumerate(cols) if c is not None)
            self.assertEqual(total, area)

    def test_optimum_is_empty(self):
        rng = random.Random(19)
        for _ in range(15):
            pts = rand_points(rng, 6)
            _, cols = dp_naive(pts, 60, 60)
            from orthoconvex.core import boundary_points, compress, covers
            xs, ys = compress(pts, 60, 60)
            for a, bs in boundary_points(pts, xs, ys).items():
                left, right = cols[a - 1], cols[a]
                if left is None or right is None:
                    continue
                for b in bs:
                    self.assertFalse(covers(left[0], left[1], b)
                                     and covers(right[0], right[1], b))

    def test_stats_sides_bounded(self):
        rng = random.Random(20)
        for _ in range(15):
            pts = rand_points(rng, 6)
            _, cols = dp_naive(pts, 60, 60)
            st = polygon_stats(pts, 60, 60, cols)
            self.assertLessEqual(st['sides'], 4)
            self.assertLessEqual(st['boundary_points'], 6)


class TestEnvelope(unittest.TestCase):
    def test_envelope_matches_brute_random(self):
        rng = random.Random(21)
        for _ in range(30):
            lines = [(rng.randint(-6, 6), rng.randint(-6, 6))
                     for _ in range(40)]
            env, bps = upper_envelope(lines)
            for x in range(-40, 41):
                v, _ = envelope_query(env, bps, F(x, 4))
                self.assertEqual(v, brute_lines(lines, F(x, 4)))

    def test_envelope_parallel_lines(self):
        env, bps = upper_envelope([(1, 0), (1, 5), (1, -3)])
        self.assertEqual(env, [(F(1), F(5))])
        self.assertEqual(bps, [])

    def test_envelope_single_line(self):
        env, bps = upper_envelope([(2, 3)])
        v, comps = envelope_query(env, bps, 10)
        self.assertEqual(v, F(23))
        self.assertEqual(comps, 0)

    def test_envelope_breakpoints_increasing(self):
        rng = random.Random(22)
        lines = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(80)]
        env, bps = upper_envelope(lines)
        self.assertEqual(bps, sorted(bps))
        self.assertEqual(len(env), len(bps) + 1)
        slopes = [m for m, _ in env]
        self.assertEqual(slopes, sorted(slopes))

    def test_envelope_query_comparisons_log(self):
        lines = [(m, -m * m) for m in range(-50, 51)]  # all on envelope
        env, bps = upper_envelope(lines)
        self.assertEqual(len(env), 101)
        _, comps = envelope_query(env, bps, F(1, 3))
        self.assertLessEqual(comps, 7)


if __name__ == '__main__':
    unittest.main()
