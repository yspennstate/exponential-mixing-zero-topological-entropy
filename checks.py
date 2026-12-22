"""Finite checks for "Exponential mixing at zero topological entropy". Exact integers and fractions only."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod


def corrected(M, t, cut, p):
    """Binomial(M, p) with the mass above cut removed and interpolated at 0, ..., t."""
    P = [comb(M, j) * p**j * (1 - p) ** (M - j) for j in range(M + 1)]
    Q = P[: cut + 1] + [F(0)] * (M - cut)
    delta = []
    for i in range(t + 1):
        d = sum(P[j] * prod(F(j - u, i - u) for u in range(t + 1) if u != i) for j in range(cut + 1, M + 1))
        delta.append(d)
        Q[i] += d
    return P, Q, delta


# 1. The example with eight chunks and p = 1/16.
P, Q, delta = corrected(8, 2, 4, F(1, 16))
units = [d * 16**8 for d in delta]
assert units == [1198821, -2990448, 1987048]
fall = [sum(q * prod(range(j - r + 1, j + 1)) for j, q in enumerate(Q)) for r in (1, 2)]
assert fall == [F(1, 2), F(7, 32)] and sum(Q) == 1
print("eight chunks: corrections", *units, "in units of 16^-8; factorial moments", *fall)

# 2. The correction keeps every factorial moment through degree t = floor(M/4) and stays nonnegative.
identities = models = 0
for M in range(8, 41):
    for p in (F(1, 2**24), F(1, 2**28), F(1, 2**32)):
        t = M // 4
        P, Q, delta = corrected(M, t, M // 2, p)
        assert min(Q) >= 0 and sum(Q) == 1
        assert all(abs(delta[i]) <= P[i] * F(1, 4**M) for i in range(t + 1))
        for r in range(t + 1):
            assert sum(q * comb(j, r) for j, q in enumerate(Q)) == comb(M, r) * p**r
            identities += 1
        models += 1
print("binomial models", models, "moment identities", identities)

# 3. Outputs U_i and U_i + U_{i+1} for five cells: which selections of the ten output bits are independent?
rows = [r for i in range(5) for r in (1 << i, (1 << i) | (1 << (i + 1)))]


def rank(vectors):
    basis = []
    for v in vectors:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


ind = sum(rank([rows[k] for k in range(10) if m >> k & 1]) == bin(m).count("1") for m in range(1024))
print("five cells: independent selections", ind, "dependent", 1024 - ind)

# 4. In the graph of overlapping m-words a path of m steps is fixed by its two end words.
def words(seq, m):
    return sorted({seq[i : i + m] for i in range(len(seq) - m + 1)})


thue = "0"
while len(thue) < 4096:
    thue += thue.translate(str.maketrans("01", "10"))
fib, prev = "01", "0"
while len(fib) < 4096:
    fib, prev = fib + prev, fib
pairs = graphs = 0
for seq in (thue, fib):
    for m in range(2, 12):
        V = words(seq, m)
        nxt = {v: [w for w in V if v[1:] == w[:-1]] for v in V}
        for v in V:
            count = {v: 1}
            for _ in range(m):
                new = {}
                for x, c in count.items():
                    for w in nxt[x]:
                        new[w] = new.get(w, 0) + c
                count = new
            assert max(count.values()) == 1
            pairs += len(count)
        graphs += 1
print("overlap graphs", graphs, "reachable end pairs", pairs, "each joined by one path")
print("ALL CHECKS PASSED")
