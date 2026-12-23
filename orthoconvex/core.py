"""Exact small-model lab for maximum-area empty orthoconvex polygons.

Lab model (self-defined, only the abstract of arXiv:2612.37472 was read):
the rectangle [0, W] x [0, H] and the point coordinates induce a compressed
grid.  A candidate polygon is a union of grid cells that is row- and
column-convex (its intersection with every row/column strip of cells is
contiguous), which is the cell-level form of orthoconvexity.  A point lies
in the interior iff the four cells around its grid vertex are all selected,
so emptiness is a constraint between adjacent column intervals.

Column i is described by its row interval [lo, hi].  Row convexity is
equivalent to: lo is valley-shaped (nonincreasing, then nondecreasing) and
hi is mountain-shaped (nondecreasing, then nonincreasing).  The DP sweeps
columns with two phase bits.  A naive transition enumerates all previous
states; an optimized transition answers 2-D orthant maxima with
prefix/suffix-max grids, split by whether the previous interval covers the
rows around the point on the shared boundary.  An independent oracle
enumerates all cell subsets.  All areas are exact Fractions.
"""
from fractions import Fraction
from itertools import combinations

F = Fraction
NEG = None  # sentinel for -infinity in max grids


def compress(points, W, H, refine=False):
    xs = sorted({F(0), F(W)} | {F(p[0]) for p in points})
    ys = sorted({F(0), F(H)} | {F(p[1]) for p in points})
    if refine:
        xs = sorted(set(xs) | {(a + b) / 2 for a, b in zip(xs, xs[1:])})
        ys = sorted(set(ys) | {(a + b) / 2 for a, b in zip(ys, ys[1:])})
    return xs, ys


def boundary_points(points, xs, ys):
    """Map column boundary index a (1..C-1) -> list of row boundaries b
    where a point sits at grid vertex (a, b)."""
    xi = {x: i for i, x in enumerate(xs)}
    yi = {y: i for i, y in enumerate(ys)}
    out = {}
    for px, py in points:
        a, b = xi[F(px)], yi[F(py)]
        if 0 < a < len(xs) - 1 and 0 < b < len(ys) - 1:
            out.setdefault(a, []).append(b)
    return out


def covers(lo, hi, b):
    """Interval [lo, hi] covers both rows around row boundary b."""
    return lo <= b - 1 and hi >= b


def col_area(xs, ys, i, lo, hi):
    return (xs[i + 1] - xs[i]) * (ys[hi + 1] - ys[lo])


def _intervals(R):
    return [(lo, hi) for lo in range(R) for hi in range(lo, R)]


def dp_naive(points, W, H, refine=False, require_overlap=False,
             skyline=False, count=False):
    """Column DP with all-pairs transitions.  Returns (area, columns) where
    columns is a list over grid columns of (lo, hi) or None.  With
    count=True returns (area, columns, n_transitions)."""
    xs, ys = compress(points, W, H, refine)
    C, R = len(xs) - 1, len(ys) - 1
    bp = boundary_points(points, xs, ys)
    intervals = [(0, hi) for hi in range(R)] if skyline else _intervals(R)
    # state: (lo, hi, plo, phi); special keys None (not started), 'done'
    # skyline: hi must be nonincreasing -> start in phi=1
    start_phi = 1 if skyline else 0
    layers = []          # per column dict state -> (value, prev_state)
    prev = {None: (F(0), None)}
    n_trans = 0
    for i in range(C):
        cur = {}
        def offer(state, value, prev_state):
            if state not in cur or value > cur[state][0]:
                cur[state] = (value, prev_state)
        for state, (val, _) in prev.items():
            if state is None:
                offer(None, val, None)
                for lo, hi in intervals:
                    offer((lo, hi, 0, start_phi),
                          val + col_area(xs, ys, i, lo, hi), None)
            elif state == 'done':
                offer('done', val, 'done')
            else:
                offer('done', val, state)
                plo_, phi_ = state[2], state[3]
                for lo, hi in intervals:
                    n_trans += 1
                    if plo_ == 1 and lo < state[0]:
                        continue
                    if phi_ == 1 and hi > state[1]:
                        continue
                    if require_overlap and (hi < state[0] or lo > state[1]):
                        continue
                    bad = False
                    for b in bp.get(i, ()):  # boundary between col i-1 and i
                        if covers(state[0], state[1], b) and covers(lo, hi, b):
                            bad = True
                            break
                    if bad:
                        continue
                    plo = 1 if (plo_ == 1 or lo > state[0]) else 0
                    phi = 1 if (phi_ == 1 or hi < state[1]) else 0
                    offer((lo, hi, plo, phi),
                          val + col_area(xs, ys, i, lo, hi), state)
        layers.append(cur)
        prev = cur
    best_state = max(prev, key=lambda s: prev[s][0])
    area = prev[best_state][0]
    columns = [None] * C
    state = best_state
    for i in range(C - 1, -1, -1):
        if isinstance(state, tuple):
            columns[i] = (state[0], state[1])
        state = layers[i][state][1]
    if count:
        return area, columns, n_trans
    return area, columns


def _orthant_grids(grid, R):
    """grid[lo][hi] -> value or None.  Returns 4 arrays of orthant maxima:
    LL[a][b]=max lo<=a,hi<=b; LG lo<=a,hi>=b; GL lo>=a,hi<=b; GG lo>=a,hi>=b."""
    def mx(u, v):
        if u is None:
            return v
        if v is None:
            return u
        return u if u >= v else v
    LL = [[None] * R for _ in range(R)]
    LG = [[None] * R for _ in range(R)]
    GL = [[None] * R for _ in range(R)]
    GG = [[None] * R for _ in range(R)]
    for a in range(R):
        for b in range(R):
            v = grid[a][b]
            if a > 0:
                v = mx(v, LL[a - 1][b])
            if b > 0:
                v = mx(v, LL[a][b - 1])
            LL[a][b] = v
    for a in range(R):
        for b in range(R - 1, -1, -1):
            v = grid[a][b]
            if a > 0:
                v = mx(v, LG[a - 1][b])
            if b < R - 1:
                v = mx(v, LG[a][b + 1])
            LG[a][b] = v
    for a in range(R - 1, -1, -1):
        for b in range(R):
            v = grid[a][b]
            if a < R - 1:
                v = mx(v, GL[a + 1][b])
            if b > 0:
                v = mx(v, GL[a][b - 1])
            GL[a][b] = v
    for a in range(R - 1, -1, -1):
        for b in range(R - 1, -1, -1):
            v = grid[a][b]
            if a < R - 1:
                v = mx(v, GG[a + 1][b])
            if b < R - 1:
                v = mx(v, GG[a][b + 1])
            GG[a][b] = v
    return LL, LG, GL, GG


def dp_fast(points, W, H, refine=False, count=False):
    """Same optimum as dp_naive (default options) via orthant-max grids.
    Returns area, or (area, ops) counting grid cells built + queries."""
    xs, ys = compress(points, W, H, refine)
    C, R = len(xs) - 1, len(ys) - 1
    bp = boundary_points(points, xs, ys)
    intervals = _intervals(R)
    prev = {}            # (lo,hi,plo,phi) -> value
    best_done = F(0)
    ops = 0
    for i in range(C):
        bs = bp.get(i, ())
        # grids[(plo,phi,cover_mask)] where cover_mask bit k = prev covers bs[k]
        grids = {}
        if prev:
            raw = {}
            for (lo, hi, plo, phi), val in prev.items():
                mask = 0
                for k, b in enumerate(bs):
                    if covers(lo, hi, b):
                        mask |= 1 << k
                g = raw.setdefault((plo, phi, mask),
                                   [[None] * R for _ in range(R)])
                if g[lo][hi] is None or val > g[lo][hi]:
                    g[lo][hi] = val
            for key, g in raw.items():
                grids[key] = _orthant_grids(g, R)
                ops += 4 * R * R
        cur = {}
        for lo, hi in intervals:
            area_i = col_area(xs, ys, i, lo, hi)
            cur_mask = 0
            for k, b in enumerate(bs):
                if covers(lo, hi, b):
                    cur_mask |= 1 << k
            for plo in (0, 1):
                # (prev_plo, lo_kind, lo_bound): kind 'ge' lo_prev>=bound,
                # 'le' lo_prev<=bound, 'lt' lo_prev<bound
                if plo == 0:
                    lo_opts = [(0, 'ge', lo)]
                else:
                    lo_opts = [(0, 'lt', lo), (1, 'le', lo)]
                for phi in (0, 1):
                    if phi == 0:
                        hi_opts = [(0, 'le', hi)]
                    else:
                        hi_opts = [(0, 'gt', hi), (1, 'ge', hi)]
                    best = None
                    if plo == 0 and phi == 0:
                        best = F(0)  # start a new polygon here
                    for pplo, lk, lb in lo_opts:
                        for pphi, hk, hb in hi_opts:
                            for (gplo, gphi, mask), og in grids.items():
                                if gplo != pplo or gphi != pphi:
                                    continue
                                if mask & cur_mask:
                                    continue
                                ops += 1
                                if lk == 'ge' and hk == 'le':
                                    v = og[2][lb][hb]
                                elif lk == 'ge' and hk == 'ge':
                                    v = og[3][lb][hb]
                                elif lk == 'ge' and hk == 'gt':
                                    v = og[3][lb][hb + 1] if hb + 1 < R else None
                                elif lk == 'le' and hk == 'le':
                                    v = og[0][lb][hb]
                                elif lk == 'le' and hk == 'ge':
                                    v = og[1][lb][hb]
                                elif lk == 'le' and hk == 'gt':
                                    v = og[1][lb][hb + 1] if hb + 1 < R else None
                                elif lk == 'lt' and hk == 'le':
                                    v = og[0][lb - 1][hb] if lb > 0 else None
                                elif lk == 'lt' and hk == 'ge':
                                    v = og[1][lb - 1][hb] if lb > 0 else None
                                else:  # lt, gt
                                    v = (og[1][lb - 1][hb + 1]
                                         if lb > 0 and hb + 1 < R else None)
                                if v is not None and (best is None or v > best):
                                    best = v
                    if best is not None:
                        cur[(lo, hi, plo, phi)] = best + area_i
        if prev:
            best_done = max(best_done, max(prev.values()))
        prev = cur
    area = best_done
    if prev:
        area = max(area, max(prev.values()))
    if count:
        return area, ops
    return area


def oracle(points, W, H):
    """Enumerate all cell subsets; keep row+column convex, empty ones."""
    xs, ys = compress(points, W, H)
    C, R = len(xs) - 1, len(ys) - 1
    bp = boundary_points(points, xs, ys)
    cell_area = [[col_area(xs, ys, i, j, j) for j in range(R)]
                 for i in range(C)]
    best = F(0)
    for mask in range(1 << (C * R)):
        cols = []
        ok = True
        area = F(0)
        for i in range(C):
            rows = [j for j in range(R) if mask >> (i * R + j) & 1]
            if rows and rows != list(range(rows[0], rows[-1] + 1)):
                ok = False
                break
            cols.append((rows[0], rows[-1]) if rows else None)
            for j in rows:
                area += cell_area[i][j]
        if not ok or area <= best:
            continue
        for j in range(R):
            seen = [i for i in range(C) if mask >> (i * R + j) & 1]
            if seen and seen != list(range(seen[0], seen[-1] + 1)):
                ok = False
                break
        if not ok:
            continue
        for a, bs in bp.items():
            left, right = cols[a - 1], cols[a]
            if left is None or right is None:
                continue
            for b in bs:
                if covers(left[0], left[1], b) and covers(right[0], right[1], b):
                    ok = False
        if ok:
            best = area
    return best


def max_empty_rectangle(points, W, H):
    xs, ys = compress(points, W, H)
    best = F(0)
    for i1, i2 in combinations(range(len(xs)), 2):
        for j1, j2 in combinations(range(len(ys)), 2):
            if any(xs[i1] < F(px) < xs[i2] and ys[j1] < F(py) < ys[j2]
                   for px, py in points):
                continue
            best = max(best, (xs[i2] - xs[i1]) * (ys[j2] - ys[j1]))
    return best


def single_point_formula(px, py, W, H):
    """Conjectured closed form: full rectangle minus smallest corner cut."""
    px, py, W, H = F(px), F(py), F(W), F(H)
    cut = min(px * py, px * (H - py), (W - px) * py, (W - px) * (H - py))
    return W * H - cut


def polygon_stats(points, W, H, columns):
    """Steps, sides touched, points on boundary, pinch columns."""
    xs, ys = compress(points, W, H)
    C, R = len(xs) - 1, len(ys) - 1
    active = [(i, c) for i, c in enumerate(columns) if c is not None]
    if not active:
        return dict(steps=0, sides=0, boundary_points=0, pinch=0, cols=0)
    steps = 0
    seq = [c for _, c in active]
    for (lo1, hi1), (lo2, hi2) in zip(seq, seq[1:]):
        steps += (lo1 != lo2) + (hi1 != hi2)
    sides = ((active[0][0] == 0) + (active[-1][0] == C - 1)
             + any(c[0] == 0 for c in seq) + any(c[1] == R - 1 for c in seq))
    pinch = sum(1 for (lo1, hi1), (lo2, hi2) in zip(seq, seq[1:])
                if hi1 < lo2 or hi2 < lo1)
    xi = {x: i for i, x in enumerate(xs)}
    yi = {y: i for i, y in enumerate(ys)}
    bpts = 0
    for px, py in points:
        a, b = xi[F(px)], yi[F(py)]
        if not (0 < a < C and 0 < b < R):
            continue
        around = 0
        for ci in (a - 1, a):
            c = columns[ci]
            if c is None:
                continue
            for rj in (b - 1, b):
                if c[0] <= rj <= c[1]:
                    around += 1
        if 1 <= around <= 3:
            bpts += 1
    return dict(steps=steps, sides=sides, boundary_points=bpts,
                pinch=pinch, cols=len(active))


# ---- upper envelope of lines (the paper's query primitive, exact) ----

def upper_envelope(lines):
    """lines: list of (m, b).  Returns (env_lines, breakpoints) where
    env_lines[k] is maximal for x in [breakpoints[k-1], breakpoints[k])."""
    by_slope = {}
    for m, b in lines:
        m, b = F(m), F(b)
        if m not in by_slope or b > by_slope[m]:
            by_slope[m] = b
    cand = sorted(by_slope.items())  # slope ascending
    stack = []  # (m, b, x_start or None)
    for m, b in cand:
        while stack:
            m2, b2, x2 = stack[-1]
            # intersection of (m2,b2) and (m,b): x = (b2-b)/(m-m2)
            x = (b2 - b) / (m - m2)
            if x2 is not None and x <= x2:
                stack.pop()
                continue
            stack.append((m, b, x))
            break
        else:
            stack.append((m, b, None))
    env = [(m, b) for m, b, _ in stack]
    bps = [x for _, _, x in stack[1:]]
    return env, bps


def envelope_query(env, bps, x):
    """Binary search; returns (value, comparisons)."""
    x = F(x)
    lo, hi, comps = 0, len(bps), 0
    while lo < hi:
        mid = (lo + hi) // 2
        comps += 1
        if x < bps[mid]:
            hi = mid
        else:
            lo = mid + 1
    m, b = env[lo]
    return m * x + b, comps


def brute_lines(lines, x):
    x = F(x)
    return max(F(m) * x + F(b) for m, b in lines)
