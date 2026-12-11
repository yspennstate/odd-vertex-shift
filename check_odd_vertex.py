"""Checks for 'Strongly irreducible shifts of finite type that are not factors of contractible subshifts'.

1. Lemma (parity): the odd vertex shift on Z^d has a point fixed by (NZ)^d iff N is even (d = 2, 3, small N),
   by solving the degree equations over GF(2) on the torus.
2. The box colouring in the proof of the periods theorem: proper along each coordinate, same-coloured distinct
   boxes at l1 distance >= L+1, periodic under (NZ)^d (d = 2).
3. The parity count in the proof of strong irreducibility: for random A, B in Z^2 at distance >= 3 and random
   points x, y, every finite component W of the free region has |T cap W| even; on each finite component a T-join
   is then found and the glued configuration is checked to have odd degree everywhere in the window.
Python 3, standard library only. Prints one line per check and ALL CHECKS PASSED at the end.
"""
import itertools
import random
import sys


def solve_gf2(rows, ncols):
    """rows: list of (int bitmask over columns, rhs bit). Returns a solution bitmask or None."""
    pivots = {}
    for mask, rhs in rows:
        for col, (pm, pr) in pivots.items():
            if mask >> col & 1:
                mask ^= pm
                rhs ^= pr
        if mask == 0:
            if rhs:
                return None
            continue
        col = mask.bit_length() - 1
        for c2 in list(pivots):
            pm, pr = pivots[c2]
            if pm >> col & 1:
                pivots[c2] = (pm ^ mask, pr ^ rhs)
        pivots[col] = (mask, rhs)
    sol = 0
    for col, (pm, pr) in pivots.items():
        if pr:
            sol |= 1 << col
    return sol


def torus_has_odd_point(N, d):
    verts = list(itertools.product(range(N), repeat=d))
    index = {v: i for i, v in enumerate(verts)}
    edges = []
    for v in verts:
        for i in range(d):
            w = list(v)
            w[i] = (w[i] + 1) % N
            edges.append((index[v], index[tuple(w)]))
    rows = []
    for vi in range(len(verts)):
        mask = 0
        for ei, (a, b) in enumerate(edges):
            if a == vi:
                mask ^= 1 << ei
            if b == vi:
                mask ^= 1 << ei
        rows.append((mask, 1))
    return solve_gf2(rows, len(edges)) is not None


def check_parity():
    for d, Ns in ((2, range(2, 8)), (3, range(2, 6))):
        for N in Ns:
            got = torus_has_odd_point(N, d)
            if got != (N % 2 == 0):
                print(f"FAIL parity d={d} N={N} solvable={got}")
                return False
            print(f"parity d={d} N={N}: (NZ)^d-periodic point exists = {got}")
    return True


def intervals(N, L):
    m, rho = divmod(N, L)
    assert m >= 2
    lengths = [L + rho if k % m == 0 else L for k in range(m)]
    if m % 2 == 0:
        cols = [k % 2 for k in range(m)]
    else:
        cols = [k % 2 for k in range(m - 1)] + [2]
    return lengths, cols


def check_colouring():
    for N, L in ((10, 5), (11, 5), (14, 5), (15, 7), (17, 5), (21, 6), (23, 11)):
        lengths, cols = intervals(N, L)
        m = len(lengths)
        if any(cols[k] == cols[(k + 1) % m] for k in range(m)):
            print(f"FAIL colouring not proper N={N} L={L}")
            return False
        if not all(L <= x < 2 * L for x in lengths) or sum(lengths) != N:
            print(f"FAIL lengths N={N} L={L}")
            return False
        # lift to Z over three periods: interval id and colour of each integer
        lab, col = {}, {}
        pos, k = 0, 0
        for rep in range(3):
            for j in range(m):
                for t in range(lengths[j]):
                    lab[pos + t] = rep * m + j
                    col[pos + t] = cols[j]
                pos += lengths[j]
        span = range(N, 2 * N)
        # periodicity of the colouring
        if any(col[a] != col[a + N] or lab[a + N] != lab[a] + m for a in range(N)):
            print(f"FAIL periodicity N={N} L={L}")
            return False
        # same colour, distinct intervals -> distance >= L+1 (checked for one point in the middle period)
        mind = min(abs(a - b) for a in span for b in range(3 * N)
                   if col[a] == col[b] and lab[a] != lab[b])
        if mind < L + 1:
            print(f"FAIL separation N={N} L={L} min={mind}")
            return False
        print(f"colouring N={N} L={L} m={m}: proper, periodic, same-colour separation {mind} >= {L + 1}")
    return True


def random_odd_torus_point(M, rng):
    """A random point of O_2 fixed by (2M Z)^2, returned as a set of edges ((a,b),(c,d)) of the torus."""
    N = 2 * M
    base = set()
    for x in range(0, N, 2):
        for y in range(N):
            base.add(((x, y), (x + 1, y)))  # horizontal dominoes
    E = set(base)
    for _ in range(3 * N * N):
        x, y = rng.randrange(N), rng.randrange(N)
        sq = [((x, y), (x + 1, y)), ((x + 1, y), (x + 1, y + 1)), ((x, y + 1), (x + 1, y + 1)), ((x, y), (x, y + 1))]
        for e in sq:
            e = norm(e, N)
            E ^= {e}
    return {norm(e, N) for e in E}, N


def norm(e, N):
    (a, b), (c, d) = e
    a, b, c, d = a % N, b % N, c % N, d % N
    return tuple(sorted(((a, b), (c, d))))


def lift_has(E, N, p, q):
    return norm((p, q), N) in E


def nbrs(p):
    x, y = p
    return [(x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)]


def random_set(K, rng):
    S = set()
    for _ in range(rng.randint(1, 4)):
        cx, cy = rng.randrange(6, K - 6), rng.randrange(6, K - 6)
        r1 = rng.randint(1, 5)
        r0 = rng.choice([0, 0, rng.randint(0, r1 - 1)])
        for x in range(cx - r1, cx + r1 + 1):
            for y in range(cy - r1, cy + r1 + 1):
                if r0 <= max(abs(x - cx), abs(y - cy)) <= r1:
                    S.add((x, y))
    return S


def check_si(trials, rng):
    K = 40
    for trial in range(trials):
        A = random_set(K, rng)
        B = random_set(K, rng)
        B = {b for b in B if all(abs(b[0] - a[0]) + abs(b[1] - a[1]) >= 3 for a in A)}
        Ex, Nx = random_odd_torus_point(rng.randint(2, 5), rng)
        Ey, Ny = random_odd_torus_point(rng.randint(2, 5), rng)
        window = {(x, y) for x in range(-3, K + 3) for y in range(-3, K + 3)}
        D = window - A - B
        fixed = set()  # edges of z with an endpoint in A or B
        for a in A:
            for b in nbrs(a):
                if lift_has(Ex, Nx, a, b):
                    fixed.add(tuple(sorted((a, b))))
        for a in B:
            for b in nbrs(a):
                if lift_has(Ey, Ny, a, b):
                    fixed.add(tuple(sorted((a, b))))
        f = {v: sum(1 for w in nbrs(v) if tuple(sorted((v, w))) in fixed) for v in D}
        T = {v for v in D if f[v] % 2 == 0}
        seen = set()
        J = set()
        nfin = 0
        for s in D:
            if s in seen:
                continue
            comp, stack, touches = [], [s], False
            seen.add(s)
            while stack:
                v = stack.pop()
                comp.append(v)
                x, y = v
                if x in (-3, K + 2) or y in (-3, K + 2):
                    touches = True
                for w in nbrs(v):
                    if w in D and w not in seen:
                        seen.add(w)
                        stack.append(w)
            if touches:
                continue  # joined to the infinite part outside the window
            nfin += 1
            tw = [v for v in comp if v in T]
            if len(tw) % 2:
                print(f"FAIL SI parity trial={trial} |W|={len(comp)} |T cap W|={len(tw)}")
                return False
            # T-join on the component: pair the T-vertices along BFS paths, sum mod 2
            cs = set(comp)
            for i in range(0, len(tw), 2):
                u, v = tw[i], tw[i + 1]
                prev = {u: None}
                queue = [u]
                for p in queue:
                    if p == v:
                        break
                    for w in nbrs(p):
                        if w in cs and w not in prev:
                            prev[w] = p
                            queue.append(w)
                p = v
                while prev[p] is not None:
                    J ^= {tuple(sorted((p, prev[p])))}
                    p = prev[p]
            # degrees on the component are now odd
            for v in comp:
                deg = sum(1 for w in nbrs(v) if tuple(sorted((v, w))) in fixed or tuple(sorted((v, w))) in J)
                if deg % 2 == 0:
                    print(f"FAIL SI degree trial={trial} at {v}")
                    return False
        for a in A | B:
            deg = sum(1 for w in nbrs(a) if tuple(sorted((a, w))) in fixed)
            if deg % 2 == 0:
                print(f"FAIL SI fixed degree trial={trial} at {a}")
                return False
        if trial < 5 or trial % 50 == 0:
            print(f"SI trial {trial}: |A|={len(A)} |B|={len(B)} finite free components={nfin}, all even, glued degrees odd")
    print(f"SI: {trials} trials passed")
    return True


def main():
    rng = random.Random(20261211)
    ok = check_parity() and check_colouring() and check_si(300, rng)
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
