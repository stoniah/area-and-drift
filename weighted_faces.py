"""Exact tests of weighted coordinate areas. Python 3.11+, standard library."""
from fractions import Fraction as Q
from itertools import combinations as choose, permutations
from functools import lru_cache


@lru_cache(maxsize=16384)
def det(rows):
    if not rows:
        return 1
    return sum((-1)**i * x * det(tuple(row[:i]+row[i+1:] for row in rows[1:]))
               for i, x in enumerate(rows[0]) if x)


def response(frame, weights, p):
    """Differentiate by replacing one row at a time, keeping minor order."""
    n = len(frame)
    mat = [[0]*n for _ in range(n)]
    area = 0
    for indices, w in weights.items():
        rows = tuple(frame[i] for i in indices)
        d = det(rows)
        if not d:
            continue
        coeff = w*d*abs(d)**(p-2)
        area += d*coeff
        for r, col in enumerate(indices):
            for i, row in enumerate(frame):
                mat[i][col] += coeff * det(rows[:r]+(row,)+rows[r+1:])
    assert area > 0
    return area, [[Q(x, area) for x in row] for row in mat]


def triple():
    weights = {(0, 1): 1, (2, 3): 1, (0, 2): Q(253, 27),
               (1, 3): Q(253, 27), (0, 3): 1, (1, 2): 1}
    vals = []
    for r in (0, Q(1, 2), Q(-1, 2)):
        frame = ((1, r), (1, -r), (r, 1), (-r, 1))
        value, mat = response(frame, weights, 4)
        vals.append(value)
        for row, (x, y) in zip(mat, frame):
            assert row == [Q(x, 2)]*2 + [Q(y, 2)]*2
    assert vals[0] > vals[1] == vals[2]
    print("Three planes, p=4, powers of area", *vals)


def level(n, I):
    if n == 4:
        return {(0, 1): 0, (2, 3): 0, (0, 2): 1,
                (1, 3): 1, (0, 3): 2, (1, 2): 2}[I]
    return sum((i+1) % n in I for i in I)


def rank_one(n, k, p):
    T = 4*n**3
    keys = list(choose(range(n), k))
    weights = {I: T**(p*level(n, I)) for I in keys}
    summed = [[Q(0)]*n for _ in range(n)]
    target = Q(k, n)
    total = Q(0)

    def generator(i, j):
        S = next(S for S in choose(sorted(set(range(n))-{i, j}), k-1)
                 if weights[tuple(sorted(S+(i,)))] > weights[tuple(sorted(S+(j,)))])
        frame = tuple(tuple(int(r == c) for c in S) +
                      (int(r == i) + T*int(r == j),) for r in range(n))
        _, P = response(frame, weights, p)
        assert P[j][i] >= Q(T, 2) and 0 <= P[i][j] <= Q(1, T)
        return P

    for i, j in choose(range(n), 2):
        A, B = generator(i, j), generator(j, i)
        a, b = A[i][j]/A[j][i], B[j][i]/B[i][j]
        masses = [target*(1-b)/(1-a*b)/A[j][i], target*(1-a)/(1-a*b)/B[i][j]]
        assert min(masses) > 0
        total += sum(masses)
        for r, c in permutations(range(n), 2):
            summed[r][c] += masses[0]*A[r][c]+masses[1]*B[r][c]
        for r in range(n):
            summed[r][r] += masses[0]*A[r][r]+masses[1]*B[r][r]
    assert total < Q(1, n)
    d = [target-summed[i][i] for i in range(n)]
    assert sum(d) == k*(1-total) and 0 < min(d) <= max(d) < 1-total
    # Decompose residual diagonal greedily into coordinate planes.
    count = 0
    while total < 1:
        I = tuple(sorted(sorted(range(n), key=d.__getitem__, reverse=True)[:k]))
        amount = min(min(d[i] for i in I),
                     min(1-total-d[j] for j in range(n) if j not in I))
        assert amount > 0
        frame = tuple(tuple(int(r == c) for c in I) for r in range(n))
        _, P = response(frame, weights, p)
        for i in I:
            d[i] -= amount
        for i in range(n):
            for j in range(n):
                summed[i][j] += amount*P[i][j]
        total += amount
        count += 1
        assert count <= n
    assert total == 1 and all(x == target for row in summed for x in row)
    return n*(n-1)+count


if __name__ == "__main__":
    triple()
    for n in range(4, 9):
        counts = [rank_one(n, k, p) for k in range(2, n-1) for p in (2, 3, 7)]
        print("n", n, "rank-one checks", len(counts), "max planes", max(counts))
