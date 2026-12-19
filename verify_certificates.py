"""Exact finite examples for Stable Commutator Length in Coxeter Groups.

Run with Python 3.9 or later. No file or network access is required.
All computations use integers, finite rings, or rational intervals.
The two independent matrix models help check normalization and orientation.
These examples do not certify the universal statements in the paper.
"""

import sys
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, permutations, product
from math import lcm, prod

if not __debug__:
    sys.exit("Assertions are required. Run without -O.")

Q = Fraction

# The predeclared counts are, respectively, unordered pairs, color states,
# active projections, simultaneous centralizers tested, weights, competing
# periods, and pairs of freely reduced words.
CASES = (
    ("PRESENTATION", 15),
    ("COLOR", 30),
    ("AXIS", 4),
    ("STABILIZER", 2),
    ("CHAIN", 2),
    ("LONGER", 3),
    ("PACKING", 8836),
)


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))


def mul(a, b):
    cols = tuple(zip(*b))
    return tuple(
        tuple(sum(x * y for x, y in zip(row, col)) for col in cols) for row in a
    )


def transpose(a):
    return tuple(zip(*a))


def mod3(a):
    return tuple(tuple(x % 3 for x in row) for row in a)


def representation(letters, infinite, odd):
    n = len(letters)
    unit = eye(n)
    gram = tuple(
        tuple(
            2
            if i == j
            else -2
            if "".join(sorted((i, j))) in infinite
            else -1
            if "".join(sorted((i, j))) in odd
            else 0
            for j in letters
        )
        for i in letters
    )
    generators = {
        letter: tuple(
            tuple(unit[i][j] - int(i == k) * gram[k][j] for j in range(n))
            for i in range(n)
        )
        for k, letter in enumerate(letters)
    }
    return gram, generators


def evaluate(w, gens):
    value = eye(len(gens))
    for s in w:
        value = mul(value, gens[s])
    return value


def power(a, n):
    assert n >= 0
    value = eye(len(a))
    for _ in range(n):
        value = mul(value, a)
    return value


def commutes(a, b):
    return mul(a, b) == mul(b, a)


def root_colors(w, gens):
    # Prefix * simple reflection * inverse prefix. Keep exact integers mod 3.
    prefix = inverse = eye(len(gens))
    result = []
    for s in w:
        prefix = mod3(mul(prefix, gens[s]))
        result.append(mod3(mul(prefix, inverse)))
        inverse = mod3(mul(gens[s], inverse))
    return result


def color_orbits(gens):
    states = set(map(mod3, gens.values()))
    queue = deque(states)
    while queue:
        a = queue.popleft()
        for t in gens.values():
            b = mod3(mul(mul(t, a), t))
            if b not in states:
                states.add(b)
                queue.append(b)
    return states


def period_mod3(a, n):
    unit = eye(len(a))
    assert all(mod3(power(a, j)) != unit for j in range(1, n))
    assert mod3(power(a, n)) == unit


def rotations(w):
    return {w[j:] + w[:j] for j in range(len(w))}


def reduce_word(w):
    stack = []
    for s in w:
        if stack and s == stack[-1]:
            stack.pop()
        else:
            stack.append(s)
    return "".join(stack)


def cyclic_core(w):
    w = reduce_word(w)
    while len(w) > 1 and w[0] == w[-1]:
        w = w[1:-1]
    return w


def packing(w, pattern):
    # Optimal number of edge-disjoint consecutive occurrences by prefix DP.
    best = [0]
    size = len(pattern)
    for end in range(1, len(w) + 1):
        count = best[-1]
        if end >= size and w[end - size : end] == pattern:
            count = max(count, 1 + best[end - size])
        best.append(count)
    return best[-1]


def signed_count(w):
    return packing(w, "abc") - packing(w, "cba")


def check_packing():
    words = [
        "".join(t)
        for n in range(6)
        for t in product("abc", repeat=n)
        if all(a != b for a, b in zip(t, t[1:]))
    ]
    assert len(words) == 94
    worst = 0
    for u, v in product(words, repeat=2):
        error = signed_count(reduce_word(u + v)) - signed_count(u) - signed_count(v)
        worst = max(worst, abs(error))
    assert worst == 1
    return len(words) ** 2, worst


def check_presentation(gram, gens):
    unit = eye(6)
    for t in gens.values():
        assert mul(t, t) == unit
        assert mul(mul(transpose(t), gram), t) == gram
    counts = Counter()
    for a, b in product(gens, repeat=2):
        if a >= b:
            continue
        pair = a + b
        t = mul(gens[a], gens[b])
        if pair in {"ab", "ac", "bc", "ef"}:
            # The block on the invariant two-space is a nontrivial unipotent.
            i, j = "abcdef".index(a), "abcdef".index(b)
            block = tuple(tuple(t[k][l] for l in (i, j)) for k in (i, j))
            assert block == ((3, -2), (2, -1))
            counts["infinite"] += 1
        else:
            m = 3 if pair in {"ad", "bd", "de"} else 2
            assert t != unit and power(t, m) == unit
            counts[m] += 1
    assert counts == {"infinite": 4, 2: 8, 3: 3}
    # An odd path forces a,b to be conjugate in W, although they are
    # distinct in the abelianization of the free product on a,b,c.
    for s, t in ["ad", "db"]:
        assert evaluate(s + t + s + t + s, gens) == gens[t]
    assert sum(gram[i][j] for i in range(3) for j in range(3)) == -6
    return sum(counts.values())


def check_axis(gens, states):
    w = "abc" * 4
    h = evaluate(w, gens)
    period_mod3(evaluate("abc", gens), 4)
    assert h != eye(6) and mod3(h) == eye(6)
    colors = root_colors(w, gens)
    active = list(dict.fromkeys(colors))
    assert set(colors) <= states
    assert [active.index(t) for t in colors] == list(range(4)) * 3
    g = evaluate("abc", gens)
    inv_g = evaluate("cba", gens)
    assert [active.index(mod3(mul(mul(g, t), inv_g))) for t in active] == [3, 0, 1, 2]
    labels = ["".join(s for s, c in zip(w, colors) if c == t) for t in active]
    assert labels == ["abc", "bca", "cab", "abc"]
    # A second detector using a long disjoint pattern rather than all adjacent pairs.
    L = 12
    pattern = labels[0] * L
    assert len(pattern) == 36
    for period in labels:
        assert period in rotations("abc")
        assert period[::-1] not in rotations("abc")
        assert pattern in period * (L + 1)
        assert pattern[::-1] not in period * (L + 1)
        assert packing(period * (2 * L + 1), pattern) == 2
        assert packing(period * (2 * L + 1), pattern[::-1]) == 0
    # The extreme labels have full parabolic closure in P. In a free product the
    # cyclic core of their product cannot lie in a proper parabolic.
    word = "a" + w + "a" + w[::-1]
    assert len(cyclic_core(word)) == 24 and set(cyclic_core(word)) == set("abc")
    assert "cba" not in rotations("abc")
    assert reduce_word("a" + "ab" + "a") == "ba"
    phi_g = Fraction(len(active), L * 4)
    lower = phi_g / (24 * len(states))
    assert phi_g == Fraction(1, 12) and lower == Fraction(1, 8640)
    return len(active), phi_g, lower


def check_stabilizers(gens, mutate):
    t = evaluate("ef", gens)
    period_mod3(t, 3)
    y = power(t, 3)
    assert y != eye(6) and mod3(y) == eye(6)
    assert all(commutes(y, gens[s]) for s in "abc")
    gram, aff = representation("abc", set(), {"ab", "ac", "bc"})
    assert gram == ((2, -1, -1), (-1, 2, -1), (-1, -1, 2))
    h = evaluate("abcabc", aff)
    x = evaluate("abcabc" if mutate else "bacbac", aff)
    r = aff["a"]
    s = evaluate("abcabc" + "a" + "cbacba", aff)
    assert s != r and mod3(s) == mod3(r)
    assert h == ((4, 0, -3), (3, 1, -3), (3, 0, -2))
    for a in (x, h):
        delta = tuple(tuple(a[i][j] - int(i == j) for j in range(3)) for i in range(3))
        assert a != eye(3) and mod3(a) == eye(3)
        assert mul(delta, delta) == ((0, 0, 0),) * 3
    assert commutes(x, h)
    # Mutating the independent translation to h passes the preceding
    # infinite-order and same-color checks but destroys wall stabilization.
    assert commutes(x, r) and commutes(x, s), (
        "AFFINE: x fails to centralize the two same-color wall reflections"
    )
    assert x == ((1, 3, -3), (0, 4, -3), (0, 3, -2))
    return 2


def check_chains(gens, phi_g):
    g = evaluate("abc", gens)
    assert commutes(g, evaluate("ef", gens))
    totals = []
    for j in (1, 2):
        components = [("d", -3), ("ed", -j)]
        exponents = [5]
        for u, exp in components:
            v = u + "cba" * (-exp) + u[::-1]
            assert evaluate(u[::-1] + v + u, gens) == power(evaluate("cba", gens), -exp)
            exponents.append(exp)
        totals.append(sum(exponents) * phi_g)
    assert totals == [Fraction(1, 12), 0]
    return len(totals), totals


def check_longer(gens):
    period_mod3(evaluate("ab", gens), 3)
    short = "abc" * 4
    c = root_colors(short, gens)[0]
    lengths = []
    for n in (1, 12, 25):
        long = (short * n + "ab") * 3
        assert cyclic_core(long) == long and long.startswith(short * n)
        assert mod3(evaluate(long, gens)) == eye(6)
        counts = Counter(long)
        assert counts["a"] == counts["b"] == counts["c"] + 3
        projected = root_colors(long, gens)
        assert projected[: len(short) * n] == root_colors(short, gens) * n
        assert projected.count(c) > 3 * n
        lengths.append(projected.count(c))
    assert lengths == [8, 74, 152]
    return len(lengths), lengths


def integer_checks():
    gram, gens = representation("abcdef", {"ab", "ac", "bc", "ef"}, {"ad", "bd", "de"})
    pairs = check_presentation(gram, gens)
    states = color_orbits(gens)
    assert len(states) == 30
    active, phi, lower = check_axis(gens, states)
    stabs = check_stabilizers(gens, False)
    n_chains, totals = check_chains(gens, phi)
    n_periods, lengths = check_longer(gens)
    packings, defect = check_packing()
    counts = pairs, len(states), active, stabs, n_chains, n_periods, packings
    assert counts == tuple(n for _, n in CASES)
    # An explicit valid M for this example is |GL(6,3)|.
    M = prod(3**6 - 3**j for j in range(6))
    epsilon = Fraction(1, 24 * M * len(states) * 12)
    assert epsilon == Fraction(1, 726879843869353574400)
    values = (
        "m2=8 m3=3 infinite=4 twice_B_on_111=-6",
        f"M={M} coarse_bound={epsilon}",
        f"p=3 L=12 edges=36 phi_g={phi} long_pattern_bound={lower}",
        "ambient=(ef)^3 affine=(bac)^2 both_nontrivial",
        "phi(c1),phi(c2)=" + ",".join(map(str, totals)),
        "q=" + ",".join(map(str, lengths)),
        f"max_observed_defect={defect}",
    )
    assert len(values) == len(CASES)
    return values


# Z[t]/(t^3-t^2-2t+1), with t=2cos(pi/7) in (9/5,19/10).
Z = (0, 0, 0)
U = (1, 0, 0)
T = (0, 1, 0)


def co(n):
    return (n, 0, 0)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def neg(a):
    return tuple(-x for x in a)


def times(a, b):
    x, y, z = a
    ell, m, n = b
    h = y * n + z * m
    k = z * n
    return (
        x * ell - h - k,
        x * m + y * ell + 2 * h + k,
        x * n + y * m + z * ell + h + 3 * k,
    )


def dot(a, b):
    v = Z
    for x, y in zip(a, b):
        v = add(v, times(x, y))
    return v


def tr(a):
    return tuple(zip(*a))


def mat(a, b):
    return tuple(tuple(dot(r, c) for c in tr(b)) for r in a)


def ring_identity(n):
    return tuple(tuple(co(int(i == j)) for j in range(n)) for i in range(n))


def red(a):
    return tuple(tuple(tuple(x % 3 for x in v) for v in r) for r in a)


def ring_power(a, n):
    b = ring_identity(len(a))
    while n:
        if n % 2:
            b = mat(b, a)
        n //= 2
        a = mat(a, a)
    return b


def matrices(G):
    I = ring_identity(len(G))
    return tuple(
        tuple(
            tuple(add(x, neg(y)) for x, y in zip(r, G[s])) if s == i else r
            for i, r in enumerate(I)
        )
        for s in range(len(G))
    )


def ev(w, S):
    a = ring_identity(len(S))
    for s in w:
        a = mat(a, S[s])
    return a


def poly(t):
    return ((t - 1) * t - 2) * t + 1


def sign(v):
    """Enclose an algebraic number by bisection at the distinguished root.

    The cubic has no rational root and is strictly increasing on the
    indicated interval. A nonzero polynomial of degree at most two
    therefore eventually has an enclosure disjoint from zero.
    """
    if v == Z:
        return 0
    ell, r = Q(9, 5), Q(19, 10)
    while True:
        L = R = 0
        for i, x in enumerate(v):
            L += x * (ell if x >= 0 else r) ** i
            R += x * (r if x >= 0 else ell) ** i
        if L > 0:
            return 1
        if R < 0:
            return -1
        c = (ell + r) / 2
        if poly(c) < 0:
            ell = c
        else:
            r = c


def walls(w, S):
    a = b = ring_identity(len(S))
    roots = []
    colors = []
    for s in w:
        roots.append(tr(a)[s])
        a = mat(a, S[s])
        colors.append(red(mat(a, b)))
        b = mat(S[s], b)
    return roots, colors


def prod3(A, G, B):
    return dot(A, tuple(dot(r, B) for r in G))


def pmod(a):
    t = ring_identity(len(a))
    I = t
    for j in range(1, 10001):
        t = red(mat(t, a))
        if t == I:
            return j
    raise AssertionError("unexpected orbit")


def color_set(S):
    todo = deque(map(red, S))
    seen = set(todo)
    while todo:
        a = todo.popleft()
        for s in S:
            b = red(mat(s, mat(a, s)))
            if b not in seen:
                seen.add(b)
                todo.append(b)
    return seen


G7 = ((co(2), Z, neg(T)), (Z, co(2), co(-1)), (neg(T), co(-1), co(2)))


def triangle():
    S = matrices(G7)
    assert poly(Q(9, 5)) < 0 < poly(Q(19, 10)) and times(T, times(T, T)) == (-1, 2, 1)
    for s in S:
        assert mat(tr(s), mat(G7, s)) == G7 and mat(s, s) == ring_identity(3)
    for i, j, m in ((0, 1, 2), (1, 2, 3), (0, 2, 7)):
        a = mat(S[i], S[j])
        assert all(
            ring_power(a, b) != ring_identity(3) for b in range(1, m)
        ) and ring_power(a, m) == ring_identity(3)
    assert sign(add(co(3), neg(times(T, T)))) < 0  # det(2B)/2
    C = color_set(S)
    assert len(C) == 378
    w = (0, 1, 2)
    a = ev(w, S)
    assert pmod(a) == 26
    roots, colors = walls(w * 52, S)
    assert set(colors) <= C and all(all(sign(x) >= 0 for x in r) for r in roots)
    assert len(set(roots)) == 156 and colors[:78] == colors[78:]
    assert Counter(Counter(colors[:78]).values()) == {1: 52, 2: 13}
    b = prod3(roots[0], G7, roots[78])
    assert b == (-36844, 53244, 66393) and sign(add(b, co(-2))) > 0
    # The odd word is a product of two involutions, since s0,s1 commute.
    assert mat(ev((0, 1), S), mat(a, ev((0, 1), S))) == ev(w[::-1], S)
    # Add an external simple root with inner products (-1,0,0) for 2B.
    todo = deque((r, 0) for r in ring_identity(3))
    seen = set(ring_identity(3))
    while todo:
        r, ell = todo.popleft()
        if ell == 12:
            continue
        for s in S:
            b = tuple(dot(row, r) for row in s)
            if b not in seen and all(sign(x) >= 0 for x in b):
                todo.append((b, ell + 1))
                seen.add(b)
    small = [r for r in seen if sign(r[0]) > 0 and sign(add(r[0], co(-2))) < 0]
    assert len(seen) == 79 and Counter(x[0] for x in small) == {T: 6, U: 3}
    inners = [prod3(x, G7, y) for x, y in combinations(small, 2) if x[0] == y[0]]
    assert len(inners) == 18 and all(sign(add(x, co(-2))) < 0 for x in inners)
    assert sum(sign(add(x, co(2))) < 0 for x in inners) == 3
    return len(roots), len(inners)


def affine():
    G = tuple(tuple(co(2 if i == j else -1) for j in range(3)) for i in range(3))
    S = matrices(G)
    h, x = (ev(w * 2, S) for w in [(0, 1, 2), (1, 0, 2)])
    a = S[0]
    s = mat(h, mat(a, ev((2, 1, 0) * 2, S)))
    assert s != a and red(a) == red(s)
    assert mat(a, x) == mat(x, a) and mat(s, x) == mat(x, s)
    assert mat(a, h) != mat(h, a) and mat(h, x) == mat(x, h)
    I = ring_identity(3)
    for z in h, x:
        D = tuple(tuple(add(v, neg(u)) for u, v in zip(j, k)) for j, k in zip(I, z))
        assert z != I and red(z) == I and mat(D, D) == ((Z,) * 3,) * 3

    # A2 translation coordinates and the finite quotient's Reynolds sum.
    def move(v, s):
        a = list(v)
        i, j = ((0, 1), (1, 2), (0, 2))[s]
        a[i], a[j] = a[j], a[i]
        if s == 2:
            a[0] += 1
            a[2] -= 1
        return tuple(a)

    def act(v, w):
        for s in reversed(w):
            v = move(v, s)
        return v

    vals = []
    for i in range(-2, 3):
        for j in range(-2, 3):
            v = (i, j, -i - j)
            y = act(v, (0, 1, 2) * 2)
            shift = tuple(t - u for t, u in zip(y, v))
            assert all(sum(p[t] for p in permutations(shift)) == 0 for t in range(3))
            vals.append(shift)
    assert len(set(vals)) == 1 and vals[0] != (0, 0, 0)
    return len(vals)


# Independent integer calculation on columns, including all reflection labels,
# and period checks by action on six-dimensional F3 vectors.
def int_action(gram, w, v):
    a = list(v)
    for i in reversed(w):
        a[i] -= sum(t * u for t, u in zip(gram[i], a))
    return tuple(a)


def roots_of(G, w):
    n = len(G)
    return [
        int_action(G, w[:i], tuple(int(j == s) for j in range(n)))
        for i, s in enumerate(w)
    ]


def six():
    G = (
        (2, -2, -2, -1, 0, 0),
        (-2, 2, -2, -1, 0, 0),
        (-2, -2, 2, 0, 0, 0),
        (-1, -1, 0, 2, -1, 0),
        (0, 0, 0, -1, 2, -2),
        (0, 0, 0, 0, -2, 2),
    )
    g = (0, 1, 2)
    z = (4, 5)

    def residue(w, v):
        return tuple(t % 3 for t in int_action(G, w, v))

    def canon(v):
        v = tuple(t % 3 for t in v)
        return min(v, tuple(-t % 3 for t in v))

    V = list(product(range(3), repeat=6))
    # Exact root-line count over the whole reduced orbit.
    seen = {canon(v) for v in V if sum(v) == 1}
    queue = deque(seen)
    while queue:
        a = queue.popleft()
        for i in range(6):
            b = canon(residue((i,), a))
            if b not in seen:
                seen.add(b)
                queue.append(b)
    assert len(seen) == 30
    # Successive sets of new columns in the manuscript, in basis order abcdef.
    layers = (
        "000012 000110 010100 012000 100100 102000 120000",
        "000112 010110 012100 100110 102100",
        "010112 012110 100112 102110 112100",
        "012112 102112 112110",
        "112112 112210",
        "112212",
        "112222",
    )
    pool = {canon(v) for v in V if sum(v) == 1}
    for row in layers:
        step = {canon(residue((i,), v)) for i in range(6) for v in pool} - pool
        assert step == {tuple(map(int, label)) for label in row.split()}
        pool.update(step)
    assert pool == seen
    seed = canon((1, 0, 0, 0, 0, 0))
    orbit = {seed}
    queue = deque([seed])
    while queue:
        a = queue.popleft()
        for i in range(6):
            b = canon(residue((i,), a))
            if b not in orbit:
                orbit.add(b)
                queue.append(b)
    assert orbit == seen
    orders = []
    for w in [g, z]:
        L = 1
        for v in V:
            u = residue(w, v)
            j = 1
            while u != v:
                u = residue(w, u)
                j += 1
                assert j <= len(V)
            L = lcm(L, j)
        orders.append(L)
    assert orders == [4, 3]
    roots = roots_of(G, g * 48)
    assert len(set(roots)) == 144
    colors = [canon(r) for r in roots]
    assert len(set(colors)) == 4 and colors == colors[:4] * 36
    assert colors[:4] == [
        tuple(map(int, col)) for col in ("100000", "120000", "012000", "001000")
    ]
    assert all(int_action(G, z * 3, r) == r for r in roots)
    # Consecutive projected edges have forward ordered internal conjugacy
    # classes. The cyclic core of the product has full parabolic closure.
    for j in range(len(roots) - 4):
        assert (g[(j + 4) % 3] - g[j % 3]) % 3 == 1
        u = (g * 48)[j : j + 5]
        c = u + u[-2:0:-1]
        assert len(c) == 8 and set(c) == set(g)
        assert all(i != k for i, k in zip(c, c[1:] + c[:1]))
    assert int_action(G, z * 3, (0, 0, 0, 0, 1, 0)) != (0, 0, 0, 0, 1, 0)
    assert int_action(G, (0, 3, 0, 3, 0), (1, 0, 0, 0, 0, 0)) == int_action(
        G, (3,), (1, 0, 0, 0, 0, 0)
    )
    assert Q(len(roots), 48) == 3
    assert Q(len(roots), 48 * 2 * 6 * len(seen)) == Q(1, 120)
    return len(roots), len(V)


def mixed():
    # A2 (finite) x universal rank-three (indefinite).
    G = (
        (2, -1, 0, 0, 0),
        (-1, 2, 0, 0, 0),
        (0, 0, 2, -2, -2),
        (0, 0, -2, 2, -2),
        (0, 0, -2, -2, 2),
    )
    g = (2, 3, 4)
    f = (0, 1)
    n = 0
    for u in [(), (0,), (1,), f, f[::-1], (0, 1, 0)]:
        for j in (1, 2, 3, 4, 6, 7, 12):
            for e in range(5):
                v = tuple(int(k == e) for k in range(5))
                r = int_action(G, (u + g) * j, v)
                assert r == int_action(G, g * j + u * j, v)
                if j % 6 == 0:
                    assert r == int_action(G, g * j, v)
            n += 1
    assert [
        sum(t) for t in ((5, -3, -2), (5, -3, -1), (-1000, 999, 1), (12, -4, -9))
    ] == [0, 1, 0, -1]
    return n


def ra_reduce(w, n):
    # Stack cancellation past commuting letters on the cycle.
    a = []
    for s in w:
        j = len(a) - 1
        while j >= 0 and (s - a[j]) % n not in (0, 1, n - 1):
            j -= 1
        if j >= 0 and a[j] == s:
            a.pop(j)
        else:
            a.append(s)
    return tuple(a)


def coxeter_involutions(w, n):
    # Use a height function. A target ordering
    # provides the orientation. Along each edge uv the necessary flip counts
    # differ by one if it reverses, and coincide if unchanged.
    v = next(x for x in range(n) if x not in w)

    def col(x):
        return ((x - v - 1) % n) % 2

    target = tuple(sorted(w, key=col))
    heights = {}
    for base in w:
        if base in heights:
            continue
        heights[base] = 0
        q = [base]
        while q:
            x = q.pop()
            for y in ((x - 1) % n, (x + 1) % n):
                if y not in w:
                    continue
                dis = int(w.index(x) < w.index(y)) - int(
                    target.index(x) < target.index(y)
                )
                h = heights[x] - dis
                if y in heights:
                    assert heights[y] == h
                else:
                    heights[y] = h
                    q.append(y)
    m = min(heights.values(), default=0)
    flips = {x: h - m for x, h in heights.items()}
    seq = []
    cur = list(w)
    while any(flips.values()):
        j = next(
            i
            for i, x in enumerate(cur)
            if flips[x] and not any((x - y) % n in (1, n - 1) for y in cur[:i])
        )
        s = cur.pop(j)
        cur.append(s)
        seq.append(s)
        flips[s] -= 1
    a = tuple(x for x in target if col(x) == 0)
    b = tuple(x for x in target if col(x))
    u = tuple(seq)
    assert not ra_reduce(u[::-1] + w + u + (a + b)[::-1], n)
    return u + a + u[::-1], u + b + u[::-1]


def odd(m, mutate=False):
    n = 2 * m + 1
    v = n - 1
    u = m - 1
    g = tuple(range(0, v, 2)) + tuple(range(1, v, 2)) + (v,)
    h = g[:-1]
    k = tuple(x for x in h if x != u)
    ell = k + (v,)
    N = (m + 1) // 2
    if mutate:
        N += 2
    # Compare words by reductions in the RACG, without using a
    # permutation quotient or the propagation formula.
    assert not ra_reduce(g * N + ell[::-1] * N + k * N + h[::-1] * N, n), (
        "CYCLE: truncated propagation identity failed"
    )
    for w in h, k, ell:
        a, b = coxeter_involutions(w, n)
        assert not ra_reduce(a + a, n) and not ra_reduce(b + b, n)
        assert not ra_reduce(w[::-1] + a + b, n)
        shift = (a + b) * (N // 2)
        if N % 2:
            two = shift + a + shift[::-1] + b
        else:
            two = shift + a + shift[::-1] + a
        assert not ra_reduce(w[::-1] * N + two, n)
    # Solve the parity constraints for both choices of the first bit.
    for b in (0, 1):
        z = [b]
        for _ in range(n - 1):
            z.append(1 - z[-1])
        assert z[0] + z[-1] != 1
    # Test the first longer window on these same finite examples.
    assert 2 * (N - 1) < m <= 2 * N
    j = N + 1
    assert ra_reduce(g * j + ell[::-1] * j + k * j + h[::-1] * j, n)
    return N


def overlap():
    # Full integer range of the four moves of a commutator.
    n = 0
    for p in range(1, 33):
        for q in range(1, p + 1):
            for e in (-1, 1):
                shifts = (0, -e * q, -p - e * q, -p, 0)
                assert max(shifts) - min(shifts) == p + q
                for r in range(2, 9):
                    assert (r + 2) * p - (p + q) >= (r - 1) * p + 1
                n += 1
    return n


def obstruction():
    # A tournament on three exceptional domains would contain a vertex
    # with an incoming and an outgoing edge. At that vertex the two other
    # domains are separated by >3 theta, yet both lie <=theta from z.
    tests = 0
    for dirs in product((0, 1), repeat=3):
        out = [0] * 3
        for (i, j), b in zip(combinations(range(3), 2), dirs):
            out[(i, j)[b]] += 1
        assert 1 in out
        tests += 1
    # Strong projections for a path of domains and one auxiliary endpoint
    # at each site. Equal ordered projections cancel even at the cutoff.
    P = range(9)

    def pi(i, x):
        return 20 * ((x > i) - (x < i))

    for i, j in permutations(P, 2):
        for x in P:
            if abs(pi(i, x) - pi(i, j)) > 1:
                assert pi(j, x) == pi(j, i)
    high = 0
    for x, y, z in product(P, repeat=3):
        a = [i for i in P if len({pi(i, p) for p in (x, y, z)}) == 3]
        high = max(high, len(a))
        assert len(a) <= 6
    assert high == 1
    return tests, len(P) ** 3


def bounds():
    # Rational majorants for the elementary hyperbolic plane estimates.
    assert Q(1, 1) / (1 - Q(1, 20)) - 1 < Q(1, 10)
    assert 2 * Q(1, 10) / (1 - Q(1, 10)) ** 2 < 1
    assert 1 + Q(3**2, 2) + Q(3**4, 24) > 8
    assert Q(18) / (1 - Q(1, 4)) == 24
    assert 3 + 24 // 2 == 15
    assert 2 * 30 + 6 == 66
    assert Q(4096, 20) > 66 and Q(2048 - 10, 20) > 90
    assert 16 * Q(1, 2**75) < Q(1, 10)
    assert 1 + Q(2**2, 2) + Q(2**4, 24) > 3
    assert 3 * (31 + 2 * 2) == 105 and 420 * 4096 == 1720320

    # Trace identities for the commutator tests over Q.
    def mul(a, b):
        x, y, z, w = a
        j, k, ell, m = b
        return x * j + y * ell, x * k + y * m, z * j + w * ell, z * k + w * m

    def inv(a):
        x, y, z, w = a
        assert x * w - y * z == 1
        return w, -y, -z, x

    def commtrace(a, b):
        m = mul(mul(a, b), mul(inv(a), inv(b)))
        return m[0] + m[3]

    for t in range(2, 10):
        d = (t, 0, 0, Q(1, t))
        rot = (Q(3, 5), Q(4, 5), -Q(4, 5), Q(3, 5))
        assert commtrace(d, rot) == 2 + Q(16, 25) * (t - Q(1, t)) ** 2
        assert commtrace((t, 1, 1, Q(2, t)), (1, t, 0, 1)) == 2 + t * t
    assert 12 * 30 * 728 * 8 == 2096640 and 12 * 30 == 360
    assert Q(144 - 4, 48) == Q(35, 12) and Q(4 * 3, 4 * 12 * 30) == Q(1, 120)
    assert 9 * lcm(*(3**i - 1 for i in range(1, 7))) == 7927920
    for d in range(1, 31):
        for k in range(1, 31):
            h = 1
            while h < k:
                h *= 3
            assert (3**d - 1) * h <= 3 ** (d * k) - 1
    return 900


def gate_control():
    G = (
        (2, -2, -2, -1, 0, 0),
        (-2, 2, -2, -1, 0, 0),
        (-2, -2, 2, 0, 0, 0),
        (-1, -1, 0, 2, -1, 0),
        (0, 0, 0, -1, 2, -2),
        (0, 0, 0, 0, -2, 2),
    )
    # Linear actions stored as lists of column images. Explore distinct
    # chambers, keeping the inverse matrix for left descents.
    I = tuple(tuple(int(i == j) for i in range(6)) for j in range(6))

    def right(a, s):
        return tuple(
            tuple(u - G[s][j] * v for u, v in zip(r, a[s])) for j, r in enumerate(a)
        )

    def left(a, s):
        return tuple(int_action(G, (s,), r) for r in a)

    def project(a):
        b = []
        while True:
            ds = [i for i in range(3) if max(a[i]) <= 0]
            if not ds:
                return tuple(b)
            assert len(ds) == 1
            b.append(ds[0])
            a = right(a, ds[0])

    def rel(w):
        if w and w[0] == 2:
            w = w[1:]
        j = 0
        while w:
            i = 1
            while i < len(w) and len(set(w[: i + 1])) < 3:
                i += 1
            w = w[i:]
            j += 1
        return j

    chambers = {I}
    frontier = {I}
    for _ in range(5):
        frontier = {left(a, s) for a in frontier for s in range(6)} - chambers
        chambers.update(frontier)
    pairs = Counter()
    for a in chambers:
        p = project(a)
        q = project(right(a, 3))
        pairs[(rel(p), rel(q))] += 1
        assert project(right(right(a, 3), 3)) == p
    assert pairs == {
        (0, 0): 118,
        (0, 1): 106,
        (0, 2): 32,
        (1, 0): 258,
        (1, 1): 180,
        (2, 0): 138,
        (2, 1): 2,
        (3, 0): 8,
    }
    return len(chambers), max(min(x) for x in pairs)


def affine_orbits():
    # The translation lattice for affine A2, with trivial, order-2, order-3
    # or full point group. Every Reynolds sum is a vector over Z.
    ident = (0, 1, 2)
    reflection = (1, 0, 2)
    groups = [
        (ident,),
        (ident, reflection),
        (ident, (1, 2, 0), (2, 0, 1)),
        tuple(permutations(ident)),
    ]

    def perm(v, p):
        return tuple(v[i] for i in p)

    def total(group, v):
        return tuple(sum(perm(v, p)[i] for p in group) for i in range(3))

    counts = []
    for group in groups:
        nonzero = 0
        for a, b in product(range(-4, 5), repeat=2):
            v = (a, b, -a - b)
            u = total(group, v)
            assert all(total(group, perm(v, p)) == u for p in group)
            assert total(group, u) == tuple(len(group) * x for x in u)
            assert all(
                sum(v[i] - perm(v, p)[i] for p in group) == len(group) * v[i] - u[i]
                for i in range(3)
            )
            nonzero += int(any(u))
        counts.append(nonzero)
    assert counts == [80, 72, 0, 0]
    return sum(81 for _ in groups)


MORE_CASES = (
    ("TRIANGLE", (156, 18)),
    ("AFFINE", 25),
    ("SIX", (144, 729)),
    ("MIXED", 42),
    ("OVERLAP", 1056),
    ("PROJECTIONS", (8, 729)),
    ("BOUNDS", 900),
    ("GATES", (842, 1)),
    ("AFFINE_ORBITS", 324),
    ("ODD_CYCLE", (29, 15)),
)


def additional_checks():
    periods = [odd(m) for m in range(2, 31)]
    values = (
        triangle(),
        affine(),
        six(),
        mixed(),
        overlap(),
        obstruction(),
        bounds(),
        gate_control(),
        affine_orbits(),
        (len(periods), max(periods)),
    )
    assert values == tuple(v for _, v in MORE_CASES)
    return (
        "type=(2,3,7) order_mod3=26 colors=378 active=65 pair_2B=(-36844,53244,66393)",
        "independent_shear=True nonzero_shift=True",
        "periods=(4,3) colors=30 forward_pairs=140 phi(abc)=3 lower_bound=1/120",
        "signed_totals=(0,1,0,-1)",
        "ranks=2..8 shift_range=p+q",
        "line_model_max_exceptions=1",
        "six_generator_bound=1/2096640 triangle_gap=1/1720320",
        "max_min_distance=1",
        "nonzero_sums=(80,72,0,0)",
        "ranks=5..61 step=2 max_N=15 failures_at_N_plus_1=29",
    )


def mutate():
    """Exercise both corruptions and verify that each fails at its intended check."""
    _, generators = representation(
        "abcdef", {"ab", "ac", "bc", "ef"}, {"ad", "bd", "de"}
    )
    tests = (
        (
            lambda: check_stabilizers(generators, True),
            "AFFINE: x fails to centralize the two same-color wall reflections",
        ),
        (lambda: odd(7, True), "CYCLE: truncated propagation identity failed"),
    )
    for run, expected in tests:
        try:
            run()
        except AssertionError as error:
            if str(error) != expected:
                raise
            print("Rejected mutated witness -", expected, file=sys.stderr)
        else:
            sys.exit("ERROR - mutation escaped detection")
    return 1


def main():
    if sys.argv[1:] == ["--mutate"]:
        return mutate()
    if sys.argv[1:]:
        print("usage: python verify_certificates.py [--mutate]", file=sys.stderr)
        return 2
    ids = CASES + MORE_CASES
    values = integer_checks() + additional_checks()
    assert len(ids) == len(values) == 17
    assert len({key for key, _ in ids}) == len(ids)
    for (key, count), value in zip(ids, values):
        print(f"PASS {key} cases={count} {value}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
