"""8 exact tables for orthoconvex-lab.  Run: python3 -m benchmarks.bench"""
import math
import random
from fractions import Fraction as F
from itertools import combinations, permutations

from orthoconvex.core import (
    brute_lines, dp_fast, dp_naive, envelope_query, max_empty_rectangle,
    oracle, polygon_stats, single_point_formula, upper_envelope,
)


def rand_points(rng, n, size=60):
    return list(zip(rng.sample(range(1, size), n),
                    rng.sample(range(1, size), n)))


def avg(vals):
    return sum(vals, F(0)) / len(vals)


def table1_oracle():
    print("== 1. DP (naive + orthant-fast) vs cell-subset oracle ==")
    bad = total = 0
    pts_all = [(x, y) for x in (1, 2) for y in (1, 2)]
    for r in range(5):
        for sub in combinations(pts_all, r):
            pts = list(sub)
            total += 1
            bad += not (dp_naive(pts, 3, 3)[0] == dp_fast(pts, 3, 3)
                        == oracle(pts, 3, 3))
    print(f"all subsets of 2x2 interior points in 3x3: {total} instances, "
          f"{bad} mismatches")
    bad = total = 0
    for p in permutations([1, 2, 3]):
        pts = [(i + 1, p[i]) for i in range(3)]
        total += 1
        bad += dp_fast(pts, 4, 4) != oracle(pts, 4, 4)
    print(f"all permutations n=3 in 4x4: {total} instances, {bad} mismatches")
    rng = random.Random(101)
    bad = total = 0
    for n in (5, 6, 7, 8):
        for _ in range(25):
            pts = rand_points(rng, n)
            total += 1
            bad += dp_fast(pts, 60, 60) != dp_naive(pts, 60, 60)[0]
    print(f"random n=5..8 fast vs naive: {total} instances, {bad} mismatches")


def table2_single_point():
    print("\n== 2. One point: closed form and position census ==")
    bad = 0
    vals = []
    for i in range(1, 20):
        for j in range(1, 20):
            p = (F(i, 20), F(j, 20))
            a = dp_fast([p], 1, 1)
            vals.append(a)
            bad += a != single_point_formula(p[0], p[1], 1, 1)
    print(f"19x19 positions: formula 1 - min corner rectangle, {bad} mismatches; "
          f"area min {float(min(vals)):.4f} (center) max {float(max(vals)):.4f} "
          f"(near corner) mean {float(avg(vals)):.4f}")


def table3_area_vs_n():
    print("\n== 3. Optimal area fraction vs n (permutation points) ==")
    rng = random.Random(103)
    for n in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32):
        vals = []
        for _ in range(30):
            ys = list(range(1, n + 1))
            rng.shuffle(ys)
            pts = [(i + 1, ys[i]) for i in range(n)]
            vals.append(dp_fast(pts, n + 1, n + 1) / F((n + 1) ** 2))
        print(f"n={n:2d} mean {float(avg(vals)):.4f} min {float(min(vals)):.4f} "
              f"max {float(max(vals)):.4f}")
    print("diagonal points (i,i) in (n+1)^2: area = (n+1)^2 - ceil(n^2/2)?")
    bad = 0
    for n in range(1, 15):
        pts = [(i, i) for i in range(1, n + 1)]
        bad += dp_fast(pts, n + 1, n + 1) != (n + 1) ** 2 - math.ceil(n * n / 2)
    print(f"n=1..14 diagonal formula mismatches: {bad}")


def table4_vs_rectangle_skyline():
    print("\n== 4. Orthoconvex vs max empty rectangle vs monotone skyline ==")
    rng = random.Random(104)
    for n in (1, 2, 4, 6, 8):
        rr, ss = [], []
        for _ in range(40):
            pts = rand_points(rng, n)
            a = dp_fast(pts, 60, 60)
            rr.append(a / max_empty_rectangle(pts, 60, 60))
            ss.append(a / dp_naive(pts, 60, 60, skyline=True)[0])
        print(f"n={n} ortho/rect mean {float(avg(rr)):.3f} max {float(max(rr)):.3f} | "
              f"ortho/skyline mean {float(avg(ss)):.3f} max {float(max(ss)):.3f}")


def table5_shape():
    print("\n== 5. Shape of the reconstructed optimum ==")
    rng = random.Random(105)
    pinch_gain = sides4 = steps_eq = total = 0
    steps, bpts = [], []
    for _ in range(300):
        n = rng.randint(2, 7)
        pts = rand_points(rng, n, 20)
        a, cols = dp_naive(pts, 20, 20)
        a2, _ = dp_naive(pts, 20, 20, require_overlap=True)
        st = polygon_stats(pts, 20, 20, cols)
        total += 1
        pinch_gain += a > a2
        sides4 += st['sides'] == 4
        steps_eq += st['steps'] == st['boundary_points']
        steps.append(st['steps'])
        bpts.append(st['boundary_points'])
    print(f"{total} instances n=2..7: pinch (corner-touch) strictly helps "
          f"{pinch_gain} times; touches all 4 sides {sides4}/{total}; "
          f"steps == boundary points {steps_eq}/{total}; "
          f"mean steps {sum(steps)/total:.2f} max {max(steps)}")


def table6_refine_and_degenerate():
    print("\n== 6. Grid refinement and degenerate positions ==")
    rng = random.Random(106)
    bad = total = 0
    for n in (3, 5, 7):
        for _ in range(20):
            pts = rand_points(rng, n, 50)
            total += 1
            bad += dp_fast(pts, 50, 50, refine=True) != dp_fast(pts, 50, 50)
    print(f"adding all midpoint coordinates: {total} instances, "
          f"{bad} area changes (compression lossless in census)")
    # duplicate x: jitter by epsilon
    eps = F(1, 1000)
    base = [(10, 5), (10, 25), (30, 15), (45, 40)]
    a = dp_fast(base, 60, 60)
    jittered = [(10 - eps, 5), (10 + eps, 25), (30, 15), (45, 40)]
    print(f"duplicate-x area {a}, jittered by 1/1000 area "
          f"{dp_fast(jittered, 60, 60)} (difference "
          f"{abs(dp_fast(jittered, 60, 60) - a)})")


def table7_complexity_envelope():
    print("\n== 7. Transition counts and line-envelope primitive ==")
    rng = random.Random(107)
    for n in (4, 8, 12, 16):
        ys = list(range(1, n + 1))
        rng.shuffle(ys)
        pts = [(i + 1, ys[i]) for i in range(n)]
        _, _, trans = dp_naive(pts, n + 1, n + 1, count=True)
        _, ops = dp_fast(pts, n + 1, n + 1, count=True)
        print(f"n={n:2d} naive transitions {trans:8d} | orthant ops {ops:8d} "
              f"| ratio {trans/ops:.1f}x")
    for nlines in (10, 40, 160):
        sizes, comps, bad = [], [], 0
        for _ in range(60):
            lines = [(rng.randint(-20, 20), rng.randint(-20, 20))
                     for _ in range(nlines)]
            env, bps = upper_envelope(lines)
            sizes.append(len(env))
            for x in (F(-7, 2), F(0), F(13, 4)):
                v, c = envelope_query(env, bps, x)
                comps.append(c)
                bad += v != brute_lines(lines, x)
        print(f"lines={nlines:3d} mean envelope size {sum(sizes)/len(sizes):.1f} "
              f"mean query comparisons {sum(comps)/len(comps):.2f} "
              f"(brute {nlines}) mismatches {bad}")


def table8_marginals():
    print("\n== 8. Point marginals: leave-one-out and two-point interaction ==")
    rng = random.Random(108)
    sub = eq = sup = 0
    ratios = []
    for _ in range(200):
        pts = rand_points(rng, 2, 40)
        a = dp_fast(pts, 40, 40)
        loss = 1600 - a
        s = (1600 - dp_fast(pts[:1], 40, 40)) + (1600 - dp_fast(pts[1:], 40, 40))
        ratios.append(loss / s)
        sub += loss < s
        eq += loss == s
        sup += loss > s
    print(f"two points: joint loss < sum of single losses {sub}/200, "
          f"equal {eq}/200, greater {sup}/200; mean ratio "
          f"{float(avg(ratios)):.3f}")
    for n in (4, 6, 8):
        sums, maxs, zeros, totp = [], [], 0, 0
        for _ in range(40):
            pts = rand_points(rng, n)
            a = dp_fast(pts, 60, 60)
            loss = 3600 - a
            margs = [dp_fast(pts[:k] + pts[k + 1:], 60, 60) - a
                     for k in range(n)]
            sums.append(sum(margs, F(0)) / loss)
            maxs.append(max(margs) / loss)
            zeros += sum(1 for m in margs if m == 0)
            totp += n
        print(f"n={n} sum of LOO marginals / total loss mean "
              f"{float(avg(sums)):.3f}; largest marginal / loss mean "
              f"{float(avg(maxs)):.3f}; zero-marginal points {zeros}/{totp}")


if __name__ == '__main__':
    table1_oracle()
    table2_single_point()
    table3_area_vs_n()
    table4_vs_rectangle_skyline()
    table5_shape()
    table6_refine_and_degenerate()
    table7_complexity_envelope()
    table8_marginals()
