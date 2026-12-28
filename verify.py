#!/usr/bin/env python3
"""Finite checks for spectral cluster estimates. No analytic estimates are tested."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial, prod


def require(ok, *details):
    if not ok:
        raise AssertionError(details)


def algebra():
    half = F(1, 2)
    count = 0
    for d in range(2, 161):
        n = d - 1
        p = F(n, 2)
        Q = F(2 * (d + 1), n)
        r, b = Q / 2, 2 / Q
        ell = (r + F(d + 2, d)) / 2
        D = p * (r - ell)
        require(F(d + 2, d) < ell < r and D == F(1, 2 * d))
        require(p * (1 - b) == b and (d + 1) / Q == p)
        require(p * (half - 1 / Q) == 1 / Q)
        require(n - d / ell == p * (1 - 1 / ell) - D / ell)
        require(D / ell < half)
        e = min(F(1, 200), p / 32)
        omega = D / (16 * ell)
        kappa = b * e / 4
        require(p + kappa - (p + 2 * e) * b == b + kappa - 2 * b * e < b)
        low = (n - d / ell + omega + (p / 2 + e) * (Q / ell - 2)) * ell
        require(low == 1 - D + ell * omega + e * (Q - 2 * ell) < 1)
        sigma = min(F(1, 200), omega / (4 * (3 * n + 2 * d / ell)))
        require(sigma * (3 * n + 2 * d / ell) < omega / 2)
        require(-half + 2 * n * sigma < 0)
        for j in range(1, 18):
            q = 2 + (Q - 2) * F(j, 17)
            uq = q / 2
            sq = 2 * min(uq, uq / (uq - 1))
            bq = 2 / q
            inv_v = (1 / sq - bq / 2) / (1 - bq)
            require(0 <= inv_v <= half and 2 < sq <= q)
            require(1 / sq == bq / 2 + (1 - bq) * inv_v)
            require((inv_v == 0) == (q <= 4))
            require(p * (1 - bq) == 2 * p * (half - 1 / q))
            require(1 - 2 / sq > 0 and (1 - bq) * F(3, 4) > 0)
            if uq <= ell:
                t = (1 - 1 / uq) / (1 - 1 / ell)
                require(t * (n - d / ell + omega) < p * (1 - 1 / uq))
            count += 1
        for i in range(11):
            # R = Lambda^(-a), volume = Lambda^(-v).
            a = F(i, 10)
            v = a + p * (1 + a)
            require(-v * (1 - b) + a == -b)
            require(p - v + a == -p * a)
            require(-a / 2 + v * (half - 1 / Q) == 1 / Q)
            for inv_q in (F(0), 1 / Q, F(1, 2), F(1, 4)):
                witness = -a / 2 + v * (half - inv_q)
                sogge = max(p * (half - inv_q), p - d * inv_q)
                require(witness <= sogge)
                if (i == 0 and inv_q >= 1 / Q) or (i == 10 and inv_q <= 1 / Q):
                    require(witness == sogge)
        if d == 2:
            require((Q, ell) == (6, F(5, 2)))
        if d == 3:
            require(Q == 4 and p - F(d, 6) == half)
        for i in range(1, 21):
            require(2 * (d + 1) + 4 * (i - p - 1) == 4 * i)
            for power in range(8):
                # (16) on a monomial times U_0, then the transport operator.
                coeff = F(i, i + power)
                require(coeff * (1 + F(power, i)) == 1)
    require(-1 + F(1, 8) + 2 * F(1, 8) == -F(5, 8))
    require(F(1, 16) + F(1, 32) < F(1, 8))
    require(-F(1, 2) + F(2, 32) < -F(1, 3))
    require(F(1, 9) > F(1, 10) and F(1, 9) < F(1, 8))
    require(37 * F(1, 9) > 4)
    print("PASS  exponents, tubes, transport and interpolation:", count, "q cases")


def inverse_and_det(matrix):
    """Gauss-Jordan with exact arithmetic on a nonsingular square matrix."""
    n = len(matrix)
    rows = [[F(x) for x in row] + [F(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    det = F(1)
    for j in range(n):
        k = next(k for k in range(j, n) if rows[k][j])
        if j != k:
            det = -det
            rows[j], rows[k] = rows[k], rows[j]
        pivot = rows[j][j]
        det *= pivot
        rows[j] = [x / pivot for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                factor = rows[i][j]
                rows[i] = [x - factor * y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows], det


def multiply(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def mixed_determinant():
    cases = 0
    for d in (1, 2, 3, 4):
        for steps in range(2, 8):
            couplings = [[[F((8 + k + i) if i == j else
                             ((3 * i + 2 * j + k) % 5) - 2)
                           for j in range(d)] for i in range(d)]
                         for k in range(steps)]
            size = (steps - 1) * d
            h = [[F(0)] * size for _ in range(size)]
            for i in range(size):
                h[i][i] = 100 + i
            for k in range(1, steps - 1):
                for i, j in product(range(d), repeat=2):
                    a, b = (k - 1) * d + i, k * d + j
                    h[a][b] = h[b][a] = -couplings[k][i][j]
            require(all(row[i] > sum(map(abs, row)) - row[i] for i, row in enumerate(h)))
            inv, det = inverse_and_det(h)
            corner = [row[-d:] for row in inv[:d]]
            endpoint = multiply(multiply(couplings[0], corner), couplings[-1])
            require(det > 0)
            require(det * inverse_and_det(endpoint)[1] ==
                    prod(inverse_and_det(c)[1] for c in couplings))
            cases += 1
    print("PASS  endpoint Schur determinant:", cases, "block Hessians")



def independent_sources():
    # Each source has at most one outgoing edge, to a different source.
    count = 0
    for n in range(1, 7):
        choices = [[-1] + [j for j in range(n) if j != i] for i in range(n)]
        for targets in product(*choices):
            neighbors = [set() for _ in targets]
            for i, target in enumerate(targets):
                if target >= 0:
                    neighbors[i].add(target)
                    neighbors[target].add(i)
            left = set(range(n))
            chosen = set()
            while left:
                i = min(left, key=lambda v: len(neighbors[v] & left))
                require(len(neighbors[i] & left) <= 2)
                chosen.add(i)
                left -= neighbors[i] | {i}
            require(3 * len(chosen) >= n)
            require(all(targets[i] not in chosen for i in chosen))
            count += 1
    print("PASS  deletion with targets retained:", count, "directed graphs")


def weighted_lists():
    # Tiny exact incidence models. These test the Cauchy-Schwarz and
    # geometric-mean steps of (25), not its geodesic coding estimates.
    masks = (1, 2, 4, 3, 5, 6)
    weights = (F(2, 3), F(1, 5), F(1, 4), F(1, 8), F(1, 3), F(1, 7))
    caps = (F(1, 9), F(1), F(1, 6), F(1, 8), F(1, 2), F(1, 5))
    check_edges = 0
    for m in (1, 2, 3):
        buckets = defaultdict(list)
        for a in product(range(len(masks)), repeat=m):
            union = 0
            for i in a:
                union |= masks[i]
            repeat = m - len(set(a))
            w = prod(weights[i] for i in a)
            b = prod(caps[i] for i in a)
            buckets[repeat].append((union, w, w * b))
        cap_square = sum((w * b) ** 2 for w, b in zip(weights, caps)) ** m
        require(cap_square == sum(v**2 for group in buckets.values() for _, _, v in group))
        for group in buckets.values():
            p = sum(w*w for _, w, _ in group)
            pb = sum(v*v for _, _, v in group)
            require(pb**2 <= p * cap_square)
        for a, b in product(buckets.values(), repeat=2):
            for dist in (0, 1, 3):
                da = [0] * len(a)
                db = [0] * len(b)
                total = F(0)
                for i, (x, _, v) in enumerate(a):
                    for j, (y, _, u) in enumerate(b):
                        if bin(x ^ y).count("1") <= dist:
                            da[i] += 1
                            db[j] += 1
                            total += u * v
                            check_edges += 1
                left = sum(v*v for _, _, v in a) * max(da)
                right = sum(u*u for _, _, u in b) * max(db)
                require(total**2 <= left * right)
    print("PASS  weighted moment inequalities:", check_edges, "incidences")


def falling(integer, j):
    return prod(integer - i for i in range(j))


def integration_by_parts():
    # State (l, tuple of sorted c_i) represents the numerator in (36).
    terms = {(0, ()): 1}
    total = 0
    for order in range(13):
        for (l, cs), coeff in terms.items():
            require(l + sum(cs) == order and all(i >= 1 for i in cs))
            require(order + len(cs) <= 2 * order)
            require(l + sum(1 + i for i in cs) <= 2 * order)
            require(coeff != 0)
        require(sum(abs(c) for c in terms.values()) <= 3**order * factorial(order))
        for power in (0, 3, 11, 55):
            for slope in (1, 2, 4, 7):
                # A(t)=t^power, Phi'(t)=t^slope at t=1.
                direct = prod(power - j * (slope + 1) - slope for j in range(order))
                expanded = sum(coeff * falling(power, l) *
                               prod(falling(slope, i) for i in cs)
                               for (l, cs), coeff in terms.items())
                require(direct == expanded)
                total += 1
        advance = defaultdict(int)
        for (l, cs), coeff in terms.items():
            advance[l + 1, cs] += coeff
            advance[l, (1,) + cs] -= (order + len(cs) + 1) * coeff
            for i, ci in enumerate(cs):
                next_cs = tuple(sorted(cs[:i] + (ci + 1,) + cs[i + 1:]))
                advance[l, next_cs] += coeff
        terms = {key: c for key, c in advance.items() if c}
    print("PASS  repeated signed integration by parts:", total, "monomial evaluations")


def quadratic(a, f):
    return sum(x * y * a[i][j] for i, x in enumerate(f) for j, y in enumerate(f))


def signed_forms():
    # Walsh characters are exactly orthogonal in counting measure after /sqrt(n).
    n = 8
    chars = [[(-1) ** bin(i & j).count("1") for j in range(n)] for i in range(n)]

    def kernel(mult):
        return [[sum(F(mult[k], n) * chars[k][i] * chars[k][j] for k in range(n))
                 for j in range(n)] for i in range(n)]

    e = kernel([1, 0, 0, 1, 0, 1, 0, 0])
    a = kernel([F(9, 8), F(1, 9), 0, 1, 0, F(3, 2), 0, F(1, 6)])
    short = kernel([F((-1)**i, i + 7) for i in range(n)])
    require(multiply(e, e) == e)
    k = [[x - y for x, y in zip(row, other)] for row, other in zip(a, short)]
    threshold = F(1, 6)
    tail = [[x if abs(x) > threshold else F(0) for x in row] for row in k]
    require(any(x < 0 for row in tail for x in row))
    require(any(0 < abs(x) <= threshold for row in k for x in row))
    count = 0
    for mask in range(1, 1 << n):
        ind = [(mask >> i) & 1 for i in range(n)]
        for sign in (chars[0], chars[3], chars[6]):
            f = [x * y for x, y in zip(ind, sign)]
            exact, maj, s, bad = (quadratic(mat, f) for mat in (e, a, short, tail))
            require(0 <= exact <= maj)
            require(abs(maj - s - bad) <= threshold * sum(ind)**2)
            require(abs(bad) <= maj + abs(s) + threshold * sum(ind)**2)
            count += 1
    print("PASS  signed tail, short subtraction and projection:", count, "forms")


def main():
    algebra()
    mixed_determinant()
    independent_sources()
    weighted_lists()
    integration_by_parts()
    signed_forms()
    print("All exact finite checks passed. Analytic estimates are outside their scope.")


if __name__ == "__main__":
    main()

