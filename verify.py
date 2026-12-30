#!/usr/bin/env python3
"""Finite checks for spectral cluster estimates. No analytic estimates are tested."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, prod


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
        require(-half + 2 * n * sigma < 0 and n * sigma < F(1, 100))
        rho = min(sigma, kappa) / 20
        omega0, mu = rho / 8, rho / 64
        require(rho / 2 == 4 * omega0 and omega0 - 2 * mu > 0)
        require(-half + 2 * n * sigma + rho / 2 < -F(1, 3))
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
    require(-1 + F(7, 8) == -F(1, 8) < -F(1, 12))
    require(F(7, 8) - F(3, 4) == F(1, 8))
    require(F(7, 8) - 2*F(3, 4) == F(-5, 8))
    require(F(1, 8) - F(3, 4) == F(-5, 8))
    require(F(7, 8) > F(4, 5))
    require(F(1, 16) + F(1, 32) < F(1, 8))
    require(-F(1, 2) + F(2, 32) < -F(1, 3))
    require(F(1, 9) > F(1, 10) and F(1, 9) < F(7, 8))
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
    # interpolation steps of (28), not its geodesic coding estimates.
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
        for repeat_level, group in buckets.items():
            p = sum(w*w for _, w, _ in group)
            pb = sum(v*v for _, _, v in group)
            require(pb**2 <= p * cap_square and pb**4 <= p**3 * cap_square)
            require(pb**10 <= p**9 * cap_square)
            # The enlarged angular cutoff allows marks up to 2. Include
            # mixed marks, zeros and equality in the factor 4**m.
            for marks in ((F(2),) * len(masks), (0, 2, 1, F(3, 2), F(1, 3), 2)):
                marked = sum(prod((weights[i] * marks[i])**2 for i in a)
                             for a in product(range(len(masks)), repeat=m)
                             if m - len(set(a)) == repeat_level)
                all_marked = sum((w * b)**2 for w, b in zip(weights, marks))**m
                require(marked <= min(4**m * p, all_marked))
                require(marked**4 <= (4**m * p)**3 * all_marked)
                require(marked**10 <= (4**m * p)**9 * all_marked)
                if min(marks) == 2:
                    require(marked == 4**m * p)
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
    require(check_edges == 112032)
    print("PASS  weighted moment inequalities:", check_edges, "incidences and marks up to 2")


def falling(integer, j):
    return prod(integer - i for i in range(j))


def integration_by_parts():
    # State (l, tuple of sorted c_i) represents the numerator in (37).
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


def numerical_margins():
    # Only the explicit numerical margins. The implicit fixed-order jet
    # thresholds are mathematical existence statements, not estimates here.
    rate = F(7 * 5, 4 * 10**3)
    require(rate == F(7, 800) < F(1, 112))
    require(F(2, 7) < F(1, 3))
    require(F(1, 2) - F(1, 784) > F(29, 60))
    require(F(29, 60) - F(1, 7) > F(1, 3))
    require(4-1-2 == 1)  # both deleted intervals strictly shorter than L0
    eps = F(9, 10)
    require(eps / (96 + 4*eps) == F(3, 332) > F(1,112))
    tail = eps / 24 - (4 + eps/6) / 112
    require(tail == F(1,2240))
    # Strict inequalities are needed at both ends. Test feasible choices
    # near the limiting coefficient as well as the displayed default.
    require(2*(3*(96+4)+1) == 602)
    for coeff in (F(1,10**6), F(1,1000), F(1,602)-F(1,10**15)):
        aa = (602*coeff+1)/2
        bb = (max(aa, F(7,8))+1)/2
        require(602*coeff < aa < bb < 1 and bb>F(7,8))
        x = coeff/aa
        a0 = (100*x+(F(1,2)-x)/3)/2
        b0 = (2*a0+F(1,2)-x-a0)/2
        c0 = (b0+a0+F(1,2)-x)/2
        require(2*a0 < b0 < c0-a0 and c0 < F(1,2)-x)
        ee = (1+96*x/(a0-4*x))/2
        require(0 < ee < 1 and x/a0 < ee/(96+4*ee))
        require(F(-3,2)+bb<0 and 1-bb>0)
    records = 0
    for m in (1, 3, 100, 10**6):
        for j, k in product((0, 1, 17, 999, 10**10), repeat=2):
            breaks = 20*m+k+2*j+4*m+k
            pieces = 21*m+breaks
            require(2*pieces + 3*m <= 120*m+4*j+4*k)
            require((4*j+4*k+4*k+4*j) == 8*(j+k))
            extra = max(j-60*m, 0)
            hj = (extra+11)//12
            require(extra <= 12*hj < extra+12)
            require((4*hj+m)*eps/2 <= (4+m)*eps/2 + extra*eps/6)
            require(-hj*eps/2 <= -eps*extra/24)
            records += 1
    for d in range(2, 161):
        n, p = d-1, F(d-1, 2)
        # New fixed-center error margins at the two tube ranges.
        require(F(1,100)+F(1,20) < p/4)
        require(-1 + F(1,100) + F(5,8) < -F(1,4))
        require(-1 + F(2,100) < -F(1,4))
        # Coefficients in the Abel inversion and the packet estimate.
        # |S^d|/|S^{d-2}| = 2*pi/(d-1); suppress the common pi.
        require(2*F(2,d-1)*p/2 == 1)
        r = F(d+1,d-1)
        require(n-F(d+1)/r == 0)
        require(1 - F(d+2,d)/r == F(2,d*(d+1)))
        if d>=3:
            for frac in (F(1,4),F(3,4),F(99,100)):
                beta = frac*F(2,d*(d+1))
                ell = r*(1-beta)
                require(F(d+2,d)<ell<r<=2)
                require((-n+F(d)/ell)*ell/r - n*beta == -1/r)
        for k in (100*d, 10**10):
            threshold = F(2*d, 2*k-d)
            require(threshold < F(d,k-d))
            require(threshold * (k-9)/d > F(2,3))
            for factor in (F(1,2),F(1),F(2)):
                tau = factor*threshold
                require((1+tau-(k+F(d,2))*tau/d <= 0) == (factor>=1))
    for d in (2, 3):
        p, n = F(d-1, 2), d-1
        if d == 3:
            beta = F(1, 8)
            require(beta/200 == F(1, 1600))
            require((1-F(4, 6)*(1-beta))/200 == F(1, 480))
            require(1-F(7,4)/2 == beta)
        for degree in (1, 2, 3, 9, 50, 10**4):
            lim = F(1,24) if d==2 else F(1,8*degree+6)
            for y in (F(1,100*degree), lim*F(99,100)):
                xi = (1/y-1/lim)/8
                a, b = (6+xi,6+xi) if d==2 else (4*degree+xi,3+xi)
                require(6 < (d-1)*b)
                if d==3:
                    require(8*degree < 2*a)
                require(2*(a+b)*y < 1 and (a+4/p-F(4,d)+2*b)*y < 1)
                require(p*(-4/p+F(4,d))+4-4*p/d==0)
    for d in range(2,161):
        p, n = F(d-1, 2), d-1
        for kappa in (F(1, 1000), F(1, 20)):
            a = (1-kappa/4-(1-kappa))/2
            u = kappa/16
            require(a > 2*u and kappa-2*u >= u)
            power = kappa/64
            eps0 = power/(2*p)
            c0 = power - p*eps0
            gamma = c0/(4*p)
            eps, xi = gamma/8, gamma/32
            require(p*gamma < c0/2 and eps < eps0)
            require(2*n*xi < p*(gamma-eps))
    print("PASS  expansion ratio", rate, "tail margin", tail, "record budgets", records)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def lorentz_rectangles():
    # The four-corner phase identity. Exact differentiation of the rank-one log:
    # derivative = (coefficient of z)/(constant term).
    count = 0
    for n in (1, 2, 3, 4, 8):
        def direction(t):
            r2 = dot(t, t)
            return (F(1), (1-r2)/(1+r2)) + tuple(2*x/(1+r2) for x in t)

        def ratio(w, v):
            c0 = (w[0]+w[1])*(v[0]+v[1])/2
            c1 = dot(w[2:], v[2:])
            c2 = (w[0]-w[1])*(v[0]-v[1])/2
            for z in (F(1, 7), F(1, 2), F(1)):
                # e^{-R} times the Lorentz boost.
                boosted = (((1+z*z)*v[0]+(1-z*z)*v[1])/2,
                           ((1-z*z)*v[0]+(1+z*z)*v[1])/2) + tuple(z*x for x in v[2:])
                require(dot(w, boosted) == c0+z*c1+z*z*c2)
            return c0, c1/c0

        points = [tuple(F((j+1)*(i+2) % 11 - 5, 3+i) for i in range(n))
                  for j in range(7)]
        tab = [[ratio(direction(a), direction(b)) for b in points] for a in points]
        for i, j, k, l in product(range(len(points)), repeat=4):
            a, b, c, d = tab[i][k], tab[i][l], tab[j][k], tab[j][l]
            require(a[0]*d[0] == b[0]*c[0])
            du = tuple(x-y for x, y in zip(points[i], points[j]))
            dv = tuple(x-y for x, y in zip(points[k], points[l]))
            require(a[1]-b[1]-c[1]+d[1] == 2*dot(du, dv))
            count += 1
    print("PASS  open-segment mixed logarithmic derivatives:", count, "rectangles")


def entropy_gram():
    # Direct ordered-tensor expansion of the Gram identity, including nonconstant draw
    # weights, zero coordinates and cancellations of opposite signs.
    rows = [[1, 1, 1, -1], [-1, -1, 1, 1], [0, 0, 1, -1],
            [1, 0, -1, -1], [1, 1, -1, -1]]
    masses = [1, 4, 2, 3, 5]
    total = sum(masses)
    unit = F(1, 4)
    num = 0
    for m in range(1, 5):
        ts = [tuple(prod(row[a] for a in A) for row in rows)
              for A in product(range(4), repeat=m)]
        left, abssum, maximum = 0, 0, 0
        for a, b in product(ts, repeat=2):
            hij = sum(x*y*p for x, y, p in zip(a, b, masses))
            left += hij*hij
            abssum += abs(hij)
            maximum = max(maximum, abs(hij))
            num += 1
        right = sum(p*q*dot(a, b)**(2*m) for p, a in zip(masses, rows)
                    for q, b in zip(masses, rows))
        require(left == right)
        require(maximum <= total and left <= maximum*abssum)
        max_entry = F(maximum, total)*unit**(2*m)
        require(max_entry <= unit**(2*m))
        require(F(abssum, total)*unit**(2*m)*max_entry >=
                F(left, total**2)*unit**(4*m))
    require(num == 69904)
    # Complex phases test conjugation in (51). Gaussian integer arithmetic
    # below uses only exactly representable small integer coordinates.
    def cross(a, b):
        z = sum(x * y.conjugate() for x, y in zip(a, b))
        require(z.real == int(z.real) and z.imag == int(z.imag))
        return int(z.real)**2 + int(z.imag)**2

    draws = ((1, 1j, -1), (1j, 1, -1j), (-1j, 0, 1))
    for m in (1, 2, 3):
        entries = [tuple(prod(row[a] for a in indices) for row in draws)
                   for indices in product(range(3), repeat=m)]
        require(sum(cross(a, b) for a, b in product(entries, repeat=2)) ==
                sum(cross(a, b)**m for a, b in product(draws, repeat=2)))
    print("PASS  ordered tensor Gram identity and absolute lower bound:", num, "entries")


def hecke_lattices():
    # Each pair (a,b,c) represents rows (a,b),(0,c), 0<=b<c.
    # Multiplicities of index p intermediates for index p^j final lattices.
    count = 0
    for p in (2, 3, 5, 7, 11):
        lines = [(0, 1)] + [(1, t) for t in range(p)]
        for j in range(2, 5):
            n = 0
            divisible = 0
            for i in range(j+1):
                a, c = p**i, p**(j-i)
                for b in range(c):
                    hits = sum((a*y-b*x) % p == 0 and c*x % p == 0
                               for x, y in lines)
                    div = a % p == b % p == c % p == 0
                    require(hits == 1+p*int(div))
                    n += 1
                    divisible += int(div)
            require(n == sum(p**i for i in range(j+1)))
            require(divisible == sum(p**i for i in range(j-1)))
            count += n
    # Gaussian denominator condition for one side above each split prime.
    margin_tests = 0
    for terms in product(((2, 1), (3, 2), (4, 1), (5, 2)), repeat=4):
        x, y = 1, 0
        for a, b in terms:
            x, y = x*a-y*b, x*b+y*a
        require(gcd(x, y) == 1)
        for s, t in product(range(-4, 5), repeat=2):
            # imaginary part of (s+it)/(x+iy) vanishes.
            if t*x == s*y:
                require((s*x+t*y) % (x*x+y*y) == 0)
            margin_tests += 1
    print("PASS  Hecke lattice chains:", count, "Gaussian trace tests:", margin_tests)


def hecke_frame():
    # Walsh triple construction in the spectral model, represented with sqrt(2)*X.
    # Every nonzero vector of F_4^j appears in one triple. Multiplication
    # by w sends (a,b) to (b,a+b) over F_2 because w^2=w+1.
    def times_w(v):
        x = 0
        for k in range(3):
            a, b = (v >> (2*k)) & 1, (v >> (2*k+1)) & 1
            x |= (b+2*(a ^ b)) << (2*k)
        return x

    def chi(a, v):
        return (-1)**bin(a & v).count("1")

    free, triples = set(range(1, 64)), []
    while free:
        a = min(free)
        b = times_w(a)
        c = a ^ b
        require(len({a, b, c}) == 3 and {a, b, c} <= free)
        require(times_w(b) == c and times_w(c) == a)
        triples.append((a, b, c))
        free -= {a, b, c}
    first, second = [], []
    for a, b, c in triples:
        x = [chi(a, v)+chi(b, v) for v in range(64)]
        z = [chi(c, v) for v in range(64)]
        require(all(2*zv == xv*xv-2 for xv, zv in zip(x, z)))
        first.append(x)
        second.append(z)
    cols = first + second
    for i, a in enumerate(cols):
        require(sum(a) == 0)
        for j, b in enumerate(cols):
            require(dot(a, b) == (64*(2 if i < len(first) else 1) if i == j else 0))
    # Arbitrary signed spectral contraction and the matrix discrepancy on the diagonal.
    for k in range(40):
        g = [F((k*i+2*i*i+1) % 17 - 8, 8) for i in range(64)]
        avg = sum(g)/64
        diag = [sum(s*x*x for s, x in zip(g, a))/128 for a in first]
        diff = [dot(g, b)/64 for b in second]
        require([x-avg for x in diag] == diff)
        require(sum(x*x for x in diff) <= dot(g, g)/64)
        require(sum(diff)**2 <= len(diff))
    # Exact four-wise Walsh alternative: with independent bits the prime
    # Chebyshev polynomials through degree four all have zero mean.
    for x in map(F, range(-12, 13)):
        require(x*x+(x*x-1)**2 == (x*x-F(1, 2))**2+F(3, 4))
    require(sum(z**4-6*z*z+4 for z in (-2,0,0,2)) == 0)
    # An exact time comb on the cyclic group of order 64: the regular
    # representation has zero trace on all nonidentity shifts.
    for j in range(129):
        require(sum((i+j) % 64 == i for i in range(64)) == 64*int(j % 64 == 0))
    print("PASS  arithmetic packet model:", len(triples), "Walsh triples, 40 contractions")


def four_wise_amplification():
    # GF(8) with modulus x^3 + x + 1. Project the cubic evaluations to
    # two bits and use the sum of the two signs as sqrt(2) X.
    def mul(a, b):
        out = 0
        while b:
            if b & 1:
                out ^= a
            b >>= 1
            a <<= 1
            if a & 8:
                a ^= 11
        return out
    q = 8
    require(all(len({mul(x, y) for y in range(q)}) == q for x in range(1, q)))
    atoms = list(product(range(q), repeat=4))
    n = len(atoms)
    first = [[2-2*(z & 1)-(z & 2) for a, b, c, d in atoms
              for z in [mul(mul(mul(a, x) ^ b, x) ^ c, x) ^ d]]
             for x in range(q)]
    for col in first:
        require(set(col) == {-2, 0, 2})
    second = [[(x*x-2)//2 for x in col] for col in first]
    pairs = {(i, j): [x*y//2 for x, y in zip(first[i], first[j])]
             for i in range(q) for j in range(i+1, q)}
    degree2 = second + list(pairs.values())
    cols = first + degree2
    for i, a in enumerate(cols):
        require(sum(a) == 0)
        for j in range(i+1):
            require(dot(a, cols[j]) == int(i == j)*n*(2 if i < q else 1))
    # The entire matrix of an arbitrary common signed contraction, with
    # the scalar diagonal removed. Distinct products occur at most twice.
    for k in range(11):
        g = [(3*i*i + 11*i*k + 5*k*i*i*i) % 103 - 51 for i in range(n)]
        if k == 0:
            g = list(pairs[(2, 6)])
        energy = sum(dot(g, a)**2 for a in degree2)
        hs2 = 0
        for i, j in product(range(q), repeat=2):
            raw = sum(s*x*y for s, x, y in zip(g, first[i], first[j]))
            err_twice = raw - 2*int(i == j)*sum(g)
            target = second[i] if i == j else pairs[tuple(sorted((i, j)))]
            require(err_twice == 2*dot(g, target))
            hs2 += err_twice**2
        require(hs2 <= 8*energy <= 8*n*dot(g, g))
    # Exact rank defect in (73) on disjoint collections of coordinate rows.
    # Use arbitrary sparse atom selections and compute matrix rank over Q.
    def rational_rank(rows):
        a = [list(map(F, row)) for row in rows]
        r = 0
        for col in range(len(a[0])):
            pivot = next((i for i in range(r, len(a)) if a[i][col]), None)
            if pivot is None:
                continue
            a[r], a[pivot] = a[pivot], a[r]
            for i in range(r+1, len(a)):
                t = a[i][col]/a[r][col]
                a[i] = [u-t*v for u, v in zip(a[i], a[r])]
            r += 1
        return r

    for mask in range(1, 256):
        chosen = [((j*533)+7) % n for j in range(8) if mask >> j & 1]
        probes = [[col[i] for col in first] for i in chosen]
        gram = [[sum(row[i]*row[j] for row in probes) for i in range(q)]
                for j in range(q)]
        r = rational_rank(probes)
        require(rational_rank(gram) == r)
        err = sum((gram[i][j]-2*len(chosen)*int(i == j))**2
                  for i, j in product(range(q), repeat=2))
        require(4*(q-r)*len(chosen)**2 <= err <= 8*n*len(chosen))
        trace_err = sum(gram[i][i] for i in range(q)) - 2*q*len(chosen)
        require(trace_err**2 <= q * err)
        require((q-r)*len(chosen) <= 2*n)
    # Split into low first-prime energy or a large quadratic vector.
    for v in range(n):
        norm2 = sum(col[v]**2 for col in first)//2
        if 2*norm2 < q:
            require(2*sum(col[v] for col in second) < -q)
        else:
            require(2*sum(col[v]**2 for col in degree2) >=
                    norm2**2 - 2*norm2 + q)
    # A diagonal toy version of the quantile estimate (75).
    for m in (5, 15, 31, 129):
        scalar = F(4, 7)
        spectrum = sorted(scalar+F((-1)**j, j+1) for j in range(m))
        require(sum((x-scalar)**2 for x in spectrum) <= 4*scalar)
        for cutoff in (F(1, 20), F(1, 3), F(2, 5)):
            num = sum(abs(x-scalar)>cutoff for x in spectrum)
            require(num*cutoff**2 <= 4*scalar)
        require((spectrum[m//2]-scalar)**2*m <= 4)
    print("PASS  all Hecke product columns:", len(cols), "on", n,
          "cubic samples, 11 full matrix discrepancies, 255 rank tests")


def main():
    numerical_margins()
    algebra()
    mixed_determinant()
    independent_sources()
    weighted_lists()
    integration_by_parts()
    signed_forms()
    entropy_gram()
    lorentz_rectangles()
    hecke_lattices()
    hecke_frame()
    four_wise_amplification()
    print("All exact finite checks passed. Analytic estimates are outside their scope.")


if __name__ == "__main__":
    main()

