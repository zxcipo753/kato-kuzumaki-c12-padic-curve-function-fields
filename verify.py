#!/usr/bin/env python3
"""Finite checks for the argument on p-adic curves. No files or packages needed.

All ranges are declared below. These are tests of identities and finite models.
No sampling, floating point arithmetic, or purported decision procedure for
arithmetic geometry is used.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import comb, gcd

checks = Counter()


def require(ok, *data):
    if not ok:
        raise AssertionError(data)


def degrees():
    # Euler characteristic of O(-d) by repeated hyperplane differences,
    # independently compared with the generalized binomial coefficient.
    row = [1] * 82
    for n in range(1, 65):
        new = [1]
        for d in range(1, len(row)):
            new.append(new[-1] - row[d - 1])
            chi = 1 - new[-1]
            require(chi == 1 - pow(-1, n) * comb(d - 1, n), n, d, chi)
            require((chi == 1) == (d <= n), n, d, chi)
            if d * d <= n:
                require(chi == 1)
            checks["Euler characteristic"] += 1
        row = new
    for ell in (2, 3, 5, 7):
        for d in range(1, 51):
            for r in range(1, 51):
                require((gcd(d, r) % ell == 0) == (d % ell == r % ell == 0))
                checks["common prime"] += 1


def symmetric_powers():
    # The series for c is (1-T)^(-c), including negative c.
    def coefficient(c, j):
        if c > 0:
            return comb(c + j - 1, j)
        return (-1)**j * comb(-c, j)

    # Count even monomials and odd subsets with the cohomological sign.
    for even, odd in product(range(9), repeat=2):
        for j in range(25):
            value = 0
            for h in range(min(j, odd) + 1):
                ways = comb(even + j - h - 1, j - h) if even else int(j == h)
                value += (-1)**h * comb(odd, h) * ways
            require(value == coefficient(even - odd, j), even, odd, j)
            checks["graded symmetric powers"] += 1

    for c in range(-64, 65):
        if not c:
            continue
        for ell in (2, 3, 5, 7):
            s = 1
            while c % (ell * s) == 0:
                s *= ell
            require(coefficient(c, s) % ell == (c // s) % ell != 0, c, ell)
            require(all(coefficient(c, j) % ell == 0 for j in range(1, s)))
            checks["prime powers in Euler characteristics"] += 1


def valuation(t, ell):
    require(t != 0)
    a = 0
    while t % ell == 0:
        t //= ell
        a += 1
    return a


def hypersurfaces():
    primes = [i for i in range(2, 65) if all(i % j for j in range(2, i))]
    for d in range(1, 65):
        euler_gcd, index, lcm = 0, 0, 1
        for n in range(1, 65):
            euler_gcd = gcd(euler_gcd, 1 - (-1)**n * comb(d - 1, n))
            if d % n == 0:
                index = gcd(index, d // n)
            lcm = lcm * n // gcd(lcm, n)
            require(euler_gcd == index == d // gcd(lcm, d), d, n)
            checks["hypersurface exponents"] += 1
            for e in range(2, index + 1):
                if index % e:
                    continue
                for ell in primes:
                    if e % ell:
                        continue
                    h = 1
                    while h * ell <= n:
                        h *= ell
                    b = ell**valuation(e, ell)
                    require(d % (e * h) == 0, d, n, e, ell)
                    for f in range(1, 65):
                        degree = b * h // gcd(b * h, f)
                        require((degree <= n) == (f % b == 0), d, n, e, ell, f)
                        if f == b:
                            require(degree == h)
                        checks["finite residue degrees"] += 1


def systems():
    # Expand P using all multidegrees. Compare with its first nonzero
    # term modulo ell and the content below that term over the integers.
    for r in range(1, 6):
        for ds in combinations_with_replacement(range(1, 9), r):
            coefficients = [1]
            shifts = {0: 1}
            for d in ds:
                new = [0] * (len(coefficients) + d)
                for j, value in enumerate(coefficients):
                    for h in range(1, d + 1):
                        new[j + h] += value * (-1)**(h + 1) * comb(d, h)
                coefficients = new
                # Independently count the shifts of Koszul terms.
                for j, value in list(shifts.items()):
                    shifts[j + d] = shifts.get(j + d, 0) - value
            for ell in (2, 3, 5, 7):
                powers = [ell**valuation(d, ell) for d in ds]
                D = sum(powers)
                require(next(j for j, c in enumerate(coefficients) if c % ell) == D)
                if D > r:
                    counts = Counter(q for q in powers if q > 1)
                    s = min(valuation(m, ell) for m in counts.values())
                    content = 0
                    for c in coefficients[:D]:
                        content = gcd(content, c)
                    require(valuation(content, ell) == s + 1, ds, ell, content)
                    top = max(q for q, m in counts.items() if valuation(m, ell) == s)
                    width = top if ell == 2 and s else top - top // ell
                    first = next(j for j, c in enumerate(coefficients) if c % ell**(s + 2))
                    require(first == D - width, ds, ell, first, D, width)
                checks["system thresholds and exponents"] += 1
            for n in range(r, sum(ds) + 2):
                for h in range(n + 1):
                    # chi(O(-1-h-j)) = (-1)^n binom(h+j,n).
                    direct = (-1)**n * sum(v * comb(h + j, n) for j, v in shifts.items())
                    triangular = sum(
                        (-1)**(n - j) * c * comb(h, n - j)
                        for j, c in enumerate(coefficients[:n + 1])
                    )
                    require(direct == triangular, ds, n, h)
                    checks["Koszul differences"] += 1

    # One orbit of i -> i+f is confined to a single class modulo the
    # gcd. Test explicitly whether it contains the full class i mod u.
    for u, ell in product(range(1, 13), (2, 3, 5, 7)):
        q = ell
        while q <= 32:
            size = u * q
            for f in range(1, 65):
                orbit, i = set(), 0
                while i not in orbit:
                    orbit.add(i)
                    i = (i + f) % size
                # All other orbits are translates. A proper such
                # intersection permits the complement of one orbit.
                full = set(range(0, size, u)) <= orbit
                require(full == (valuation(f, ell) <= valuation(u, ell)), u, q, f)
                if not full:
                    require({j % u for j in range(size) if j not in orbit} == set(range(u)))
                checks["norm coordinate orbits"] += 1
            q *= ell


def cubic_planes():
    # Work in F_q[X]/(P) with P monic of degree 9. The Frobenius tests
    # exclude factors of degrees 1 and 3, and force the quotient to be a field.
    def sub(a, b):
        return tuple((x - y) % q for x, y in zip(a, b))

    def mul(a, b):
        c = [0] * 17
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i + j] += x * y
        for i in range(16, 8, -1):
            for j, v in enumerate(P):
                c[i - 9 + j] -= c[i] % q * v
        return tuple(x % q for x in c[:9])

    def power(a, n):
        b = one
        while n:
            if n % 2:
                b = mul(a, b)
            a = mul(a, a)
            n //= 2
        return b

    one = (1,) + (0,) * 8
    alpha = (0, 1) + (0,) * 7
    for q, coeff in ((2, (1, 1, 0, 0)), (3, (1, 0, 1, 2)),
                     (5, (1, 0, 1, 3)), (7, (1, 0, 1, 0))):
        P = coeff + (0,) * 5
        a = [alpha]
        for _ in range(9):
            a.append(power(a[-1], q))
        require(a[9] == alpha and power(sub(a[3], a[0]), q**9 - 1) == one)
        # Moore determinant for 1, alpha, alpha^q over the cubic subfield.
        require(mul(sub(a[3], a[0]), sub(a[7], a[1])) !=
                mul(sub(a[6], a[0]), sub(a[4], a[1])))
        # On plane i the remaining coordinates get the two lists of
        # conjugate slopes. On the common line these lists must agree.
        planes = [{(i + j + 1) % 3: {a[i + j + 3 * h] for h in range(3)}
                   for j in (0, 1)} for i in range(3)]
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            require(planes[i][k] == planes[j][k] and len(planes[i][k]) == 3)
            checks["conjugate cubic planes"] += 1


class Quadratic:
    """R[w]/(w^2+a*w+b) over R = Z/p^j, with irreducible reduction."""

    def __init__(self, p, j):
        self.m = pow(p, j)
        self.a, self.b = next(
            (a, b)
            for a, b in product(range(p), repeat=2)
            if all((t * t + a * t + b) % p for t in range(p))
        )

    def mul(self, x, y):
        u, v = x
        s, t = y
        return (
            (u * s - self.b * v * t) % self.m,
            (v * s + u * t - self.a * v * t) % self.m,
        )

    def bar(self, x):
        return ((x[0] - self.a * x[1]) % self.m, -x[1] % self.m)

    def norm(self, x):
        return (x[0] * x[0] - self.a * x[0] * x[1] + self.b * pow(x[1], 2)) % self.m

    def power(self, x, n):
        r = (1, 0)
        for _ in range(n):
            r = self.mul(r, x)
        return r


def fields():
    for p, precision in ((2, 4), (3, 3), (5, 2), (7, 2)):
        for j in range(1, precision + 1):
            R = Quadratic(p, j)
            units = [z for z in product(range(R.m), repeat=2) if z[0] % p or z[1] % p]
            targets = {a for a in range(R.m) if a % p}
            norms = Counter()
            for z in units:
                n = R.norm(z)
                require(R.mul(z, R.bar(z)) == (n, 0), p, j, z)
                require(R.bar(R.bar(z)) == z)
                norms[n] += 1
                checks["unramified local units"] += 1
            require(set(norms) == targets and len(set(norms.values())) == 1)
            if j > 1:
                require(
                    {R.norm(z) for z in units if z[0] % p == 1 and z[1] % p == 0}
                    == {a for a in targets if a % p == 1}
                )
            if j != 1:
                continue
            q = p * p
            for z in units:
                require(R.power(z, p) == R.bar(z))
                require(R.power(z, p + 1) == (R.norm(z), 0))
                for t in units:
                    require(R.norm(R.mul(z, t)) == R.norm(z) * R.norm(t) % p)
                    checks["finite-field norm products"] += 1
            # F_q^* tensor F_q^* is cyclic. Compute the index of the
            # subgroup spanned by the full set of Steinberg relators.
            for g in units:
                log = {R.power(g, i): i for i in range(q - 1)}
                if len(log) == q - 1:
                    break
            require(len(log) == q - 1)
            idx = q - 1
            for z in units:
                if z == (1, 0):
                    continue
                t = ((1 - z[0]) % p, -z[1] % p)
                idx = gcd(idx, log[z] * log[t])
                checks["finite-field Steinberg"] += 1
            require(idx == 1)
            # Last-slot convention throughout. The boundary of {u, pi} is u.
            for a, b in product(range(-3, 4), repeat=2):
                for u in range(1, p):
                    for z in units:
                        h = R.mul(
                            R.power(z, -a % (q - 1)),
                            (pow(u, b, p) * (1 - 2 * ((a * b) % 2)) % p, 0),
                        )
                        require(R.norm(h) == tame(p, a, u, 2 * b, R.norm(z)))
                        checks["unramified projection formula"] += 1


def tame(p, a, u, b, v):
    return ((1 - 2 * ((a * b) % 2)) * pow(u, b, p) * pow(v, -a, p)) % p


def local_symbols():
    for p in (2, 3, 5, 7):
        # Test the last-slot sign separately from the projection formulas.
        for u in range(1, p):
            require(tame(p, 0, u, 1, 1) == u)
            require(tame(p, 1, 1, 0, u) == pow(u, -1, p))
        # Exhaust the displayed p-adic unit representatives x = p^a u.
        # Compute 1-x by exact fractions, including the cancellation case.
        for a in range(-4, 5):
            for u in range(1, pow(p, 3)):
                if u % p == 0:
                    continue
                y = 1 - pow(Fraction(p), a) * u
                if y == 0:
                    continue
                b = 0
                while y.numerator % p == 0:
                    y /= p
                    b += 1
                while y.denominator % p == 0:
                    y *= p
                    b -= 1
                v = y.numerator * pow(y.denominator, -1, p) % p
                require(tame(p, a, u, b, v) == 1, p, a, u, b, v)
                checks["local Steinberg"] += 1
        # Eisenstein extension alpha^e = pi. The norm of alpha is
        # (-1)^(e+1) pi. The projection identity includes wild e.
        for a, b in product(range(-3, 4), repeat=2):
            for u, v in product(range(1, p), repeat=2):
                for e in range(1, 9):
                    unit = (pow(-1, (e + 1) * b % 2) * pow(v, e, p)) % p
                    require(tame(p, e * a, u, b, v) == tame(p, a, u, b, unit))
                    checks["ramified projection formula"] += 1

    # Coordinates record first and second orders, in that order.
    # Taking the first uniformizer in the last slot fixes the sign.
    def invariant(x, y):
        return x[1] * y[0] - x[0] * y[1]

    second, first = (0, 1), (1, 0)
    require(invariant(second, first) == 1)
    require(invariant(first, second) == -1)
    # On two successive parameter symbols the alternating valuation
    # determinant changes by e_1 e_2. Restricting the last character
    # supplies f. For top invariants corestriction is the identity.
    for a, b, c, d in product(range(-2, 3), repeat=4):
        for e, h, f in product(range(1, 5), repeat=3):
            for t in (-2, -1, 0, 1, 2):
                x, y = (e * a, t * a + h * b), (e * c, t * c + h * d)
                require(f * invariant(x, y) == e * h * f * invariant((a, b), (c, d)))
                checks["two-stage degree rule"] += 1


def cyclic_cohomology():
    for r in (2, 3, 5):
        for m in (2, 3, 4, 5):
            image, aug_kernel, diff_kernel, diag = set(), set(), set(), set()
            for x in product(range(m), repeat=r):
                d = tuple((x[i - 1] - x[i]) % m for i in range(r))
                image.add(d)
                if sum(x) % m == 0:
                    aug_kernel.add(x)
                if not any(d):
                    diff_kernel.add(x)
                diag.add((sum(x) % m,) * r)
                checks["cyclic exact sequences"] += 1
            require(image == aug_kernel and diag == diff_kernel)
    # Compute Z^2 and B^2 using normalized inhomogeneous cochains,
    # independently of the periodic resolution. Trivial C_r action.
    for r, m in product((2, 3), (2, 3, 4, 5)):
        pairs = list(product(range(1, r), repeat=2))
        boundaries = set()
        for tail in product(range(m), repeat=r - 1):
            h = (0,) + tail
            boundaries.add(tuple((h[a] + h[b] - h[(a + b) % r]) % m for a, b in pairs))
        cycles = set()
        for vals in product(range(m), repeat=len(pairs)):
            c = dict(zip(pairs, vals))

            def val(a, b):
                return c.get((a % r, b % r), 0)

            if all(
                (val(b, d) - val(a + b, d) + val(a, b + d) - val(a, b)) % m == 0
                for a, b, d in product(range(r), repeat=3)
            ):
                cycles.add(vals)
            checks["normalized two-cochains"] += 1
        require(boundaries <= cycles)
        require(len(cycles) == gcd(r, m) * len(boundaries))


def conjugation():
    # Small noncommuting analogue of separate conjugation into one Sylow.
    # The projection S_3 -> C_2 is sign. Each stabilizer of a letter
    # contains a transposition. Two distinct such stabilizers intersect
    # trivially before conjugation.
    letters = tuple(range(3))
    group = list(permutations(letters))

    def times(x, y):
        return tuple(x[y[i]] for i in letters)

    def conj(s, g):
        return times(times(s, g), tuple(s.index(i) for i in letters))

    swaps = [g for g in group if g != letters and times(g, g) == letters]
    for g, h, j in product(swaps, repeat=3):
        for a in (g, h):
            require(any(conj(s, a) == j for s in group))
            checks["separate Sylow comparisons"] += 1
        if g != h:
            require({letters, g} & {letters, h} == {letters})
    # Geometric components form a Frobenius orbit. Check all commuting
    # shifts of order dividing ell, including the trivial one.
    for ell in (2, 3, 5, 7):
        for d in range(1, 121):
            for c in range(d):
                if ell * c % d:
                    continue
                # Ring actions have equal shifts on the common constants.
                # An embedding i changes by b - c under the diagonal.
                b = c or d
                require(ell * b % d == 0)
                require((ell * b) // gcd(b, ell * b) == ell)
                for i in range(d):
                    require((b + i) % d == (i + c) % d)
                    require((b + i - c) % d == i)
                checks["Frobenius descent"] += 1


def boundary(edges, weights, internal, p):
    out = [0] * internal
    for (a, b), x in zip(edges, weights):
        if a < internal:
            out[a] += x
        if b < internal:
            out[b] -= x
    return tuple(t % p for t in out)


def scalar(x, y, p):
    return sum(a * b for a, b in zip(x, y)) % p


def graph_flows():
    # Three components forming a circuit, a separate terminal at each.
    # Suppress bivalent point vertices. Each edge may have one fixed
    # lift of degree ell or ell permuted lifts of degree one.
    all_edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 4), (2, 5)]
    for p in (2, 3):
        coeffs = list(product(range(p), repeat=6))
        flows = [x for x in coeffs if not any(boundary(all_edges, x, 3, p))]
        require(len(flows) == pow(p, 3))
        for mask in product((0, 1), repeat=6):
            edges = [e for e, b in zip(all_edges, mask) if b]

            def keep(x):
                return tuple(a for a, b in zip(x, mask) if b)

            kernel = set()
            for x in flows:
                restriction = tuple(
                    deg * a % p
                    for a, b in zip(x, mask)
                    for deg in ([p] if b else [1] * p)
                )
                if not any(restriction):
                    kernel.add(keep(x))
                checks["fixed flag restrictions"] += 1
            vals = list(product(range(p), repeat=len(edges)))
            targets = {x for x in vals if not any(boundary(edges, x, 3, p))}
            require(kernel == targets)
            potentials = set()
            for z in product(range(p), repeat=3):
                f = z + (0, 0, 0)
                potentials.add(tuple((f[b] - f[a]) % p for a, b in edges))
            for w in vals:
                zero = all(scalar(w, x, p) == 0 for x in targets)
                require(zero == (w in potentials), mask, w)
                checks["flow annihilators"] += 1
        # Push a flow down two sheets sharing a vertex. The edge
        # between the two middle vertices contracts. Pair against every
        # target cochain, including the two terminal coordinates.
        src = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4), (3, 5)]
        dst = [(0, 1), (1, 2), (0, 3), (2, 4)]
        projection = [0, 0, None, 1, 1, 2, 3]
        for x in product(range(p), repeat=len(src)):
            if any(boundary(src, x, 4, p)):
                continue
            y = tuple(
                sum(a for a, b in zip(x, projection) if b == j) % p for j in range(4)
            )
            require(not any(boundary(dst, y, 3, p)))
            for w in product(range(p), repeat=4):
                pull = [0 if j is None else w[j] for j in projection]
                require(scalar(pull, x, p) == scalar(w, y, p))
                checks["push-pull on edges"] += 1
    # All connected simple exceptional graphs through four vertices.
    for n in range(1, 5):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for enabled in product((0, 1), repeat=len(edges)):
            keep = [e for e, on in zip(edges, enabled) if on]
            tree, seen = [], {0}
            while True:
                edge = next(
                    (
                        (i, j) if i in seen else (j, i)
                        for i, j in keep
                        if (i in seen) != (j in seen)
                    ),
                    None,
                )
                if edge is None:
                    break
                tree.append(edge)
                seen.add(edge[1])
            if len(seen) != n:
                continue
            for p in (2, 3, 5):
                for z in product(range(p), repeat=n):
                    if sum(z) % p:
                        continue
                    load, amounts = list(z), []
                    for i, j in reversed(tree):
                        amounts.append(-load[j] % p)
                        load[i] += load[j]
                    # Reinsert nontree edges in their original orientations.
                    # A discarded smooth incidence at each vertex adds zero.
                    routed = dict(zip(tree, reversed(amounts)))
                    weights = [
                        routed.get((i, j), 0) - routed.get((j, i), 0)
                        for i, j in keep
                    ]
                    require(boundary(keep, weights, n, p) == z)
                    extra = [(i, n + i) for i in range(n)]
                    require(
                        boundary(keep + extra, weights + [0] * n, 2 * n, p)
                        == z + (0,) * n
                    )
                    checks["exceptional fibre routing"] += 1


def det(v, w):
    return v[0] * w[1] - v[1] * w[0]


def ray(v, w, a, b):
    return (a * v[0] + b * w[0], a * v[1] + b * w[1])


def slope(v):
    return Fraction(v[1], sum(v))


def subdivisions():
    for a, b in product(range(1, 61), repeat=2):
        if gcd(a, b) != 1:
            continue
        left, right = (1, 0), (0, 1)
        for _ in range(a + b):
            mid = ray(left, right, 1, 1)
            require(det(left, mid) == det(mid, right) == 1)
            if mid == (a, b):
                break
            if det(mid, (a, b)) > 0:
                left = mid
            else:
                right = mid
        require(mid == (a, b), a, b)
        checks["Euclidean extractions"] += 1
    for a, b, c, d in product(range(6), repeat=4):
        u, v = (a, c), (b, d)
        if not det(u, v):
            continue
        # Exponents of x^i y^j transform by the transpose.
        exps = {ray((a, b), (c, d), i, j) for i, j in product(range(5), repeat=2)}
        require(len(exps) == 25)
        low, high = sorted((slope(u), slope(v)))
        for s, t in product(range(1, 8), repeat=2):
            z = ray(u, v, s, t)
            require(low < slope(z) < high)
            require(det(z, v) == s * det(u, v) and det(u, z) == t * det(u, v))
            checks["monomial interval"] += 1
        # Compare projected edge integrals with the cumulative function.
        # The second incidence is traversed backwards for a vertical
        # endpoint and forwards for a horizontal terminal.
        for p in (2, 3, 5):
            for l, r in product(range(p), repeat=2):
                path = [
                    slope(u),
                    slope(ray(u, v, 2, 1)),
                    slope(ray(u, v, 1, 2)),
                    slope(v),
                ]
                # Vertices 0, 1, 2 denote the left divisor, centre, right end.
                vertices = [0 if t == 0 else 2 if t == 1 else 1 for t in path]
                for horizontal in (False, True):
                    second = (1, 2) if horizontal else (2, 1)
                    edges = {(0, 1): l, second: r}
                    signed = r if horizontal else -r
                    potential = (0, l, l + signed)
                    total = 0
                    for x, y in zip(vertices, vertices[1:]):
                        weight = edges.get((x, y), 0) - edges.get((y, x), 0)
                        require(weight == potential[y] - potential[x])
                        total += weight
                    expected = (l if low == 0 else 0) + (signed if high == 1 else 0)
                    require(total % p == ((1 if det(u, v) > 0 else -1) * expected) % p)
                    checks["subdivision integrals"] += 1


def main():
    checks.clear()
    for test in (
        degrees,
        symmetric_powers,
        hypersurfaces,
        systems,
        cubic_planes,
        fields,
        local_symbols,
        cyclic_cohomology,
        conjugation,
        graph_flows,
        subdivisions,
    ):
        test()
    for name in sorted(checks):
        print("%-36s %9d" % (name, checks[name]))
    print("PASS")


if __name__ == "__main__":
    main()
