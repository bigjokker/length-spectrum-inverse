"""Numerical controls for the ordinary inverse on the 105 pencil (Section 6 of the paper).

Standalone: Python 3.10+, standard library only, exact rational arithmetic, no other module of this package.
It checks literal examples. It does not prove the interval statement: that is the interval search
(pencil/window.py) together with the argument of Section 6 of the paper. A scalar sample alone proves no interval
statement.

Objects.  A105, X, R are the matrices of Section 6 of the paper; the members are L1 = Z^4 and L2 = R Z^4 in the
metric s A105 + t X, slope r = t/s.  Window rays p = (u, v), u, v >= 0, give the metric u M0 + v M1 with
M0 = (A105 - X)/4, M1 = (A105 + 7X)/4, so r = (7v - u)/(u + v); the cap 28 of the window becomes 28 (u + v).
Norm = squared length.  Counts below count vectors with both signs unless they say "pairs".

Controls (exact inputs in CONTROLS):
  merger rays  (1,0), (3,1), (1,1), (1,3), (0,1)   r = -1, 1, 3, 5, 7: all isometries L2 -> L1 and one class
  nonmerger    (7,1)                                r = 0: no isometry, exactly two classes
  outside      (s,t) = (5,-12)                      r = -12/5 before reduction: U^T (5A105 - 12X) U = (3A105 + 11X)/2
                                                    (slope 11/3, window ray (5,7)); no isometry, two classes, cap 168
  foil         p = (1,3) undivided (A105 + 5X)      the false candidate of Section 6 of the paper, Gram with upper
                                                    triangle (8,2,4,2,12,2,0,16,-6,24): det 25,600, first count
                                                    difference at norm 28, 8 versus 6 vectors
  coverage     optional, from pencil/FULL.json: the placements of each member tile the closed window
Entry points: run(scalar=True, full_json=None) -> dict (raises AssertionError on any failure);
command line: python -I -B pencil_controls.py [path/to/pencil/FULL.json] [--no-scalar]; prints JSON, exit 0 / 1.
"""
import json, math, sys
from fractions import Fraction as Fr
from itertools import product
from collections import Counter

A105 = ((8, 2, 1, -3), (2, 12, 5, -1), (1, 5, 16, 3), (-3, -1, 3, 22))
X = ((0, 2, 1, 1), (2, 4, 1, -1), (1, 1, 0, 3), (1, -1, 3, 6))
TWO_R = ((0, 2, 0, -2), (-1, -1, 1, -2), (1, -1, -1, 0), (-1, 1, -1, 0))
U = ((0, 1, 1, 0), (-1, 0, 0, 1), (0, 0, 0, -1), (0, 0, 1, 0))
FOIL = ((8, 2, 4, 2), (2, 12, 2, 0), (4, 2, 16, -6), (2, 0, -6, 24))
CONTROLS = {
    'merger r=-1': {'ray': (1, 0), 'isometries': 32, 'classes': 1},
    'merger r=1': {'ray': (3, 1), 'isometries': 2, 'classes': 1},
    'merger r=3': {'ray': (1, 1), 'isometries': 8, 'classes': 1},
    'merger r=5': {'ray': (1, 3), 'isometries': 2, 'classes': 1},
    'merger r=7': {'ray': (0, 1), 'isometries': 288, 'classes': 1},
    'nonmerger r=0': {'ray': (7, 1), 'isometries': 0, 'classes': 2},
}
OUTSIDE = {'st': (5, -12), 'reduced_st': (Fr(3, 2), Fr(11, 2)), 'reduced_ray': (5, 7), 'cap': 168, 'isometries': 0, 'classes': 2}
FOIL_EXPECT = {'ray': (1, 3), 'det': 25600, 'first_gap': 28, 'foil_count': 8, 'member_count': 6, 'bound': 112}

def T(M): return [list(r) for r in zip(*M)]
def mul(A, B): return [[sum(a * b for a, b in zip(r, c)) for c in zip(*B)] for r in A]
def lin(a, M, b, N): return [[a * x + b * y for x, y in zip(r, s)] for r, s in zip(M, N)]
def det(M):
    M = [[Fr(x) for x in r] for r in M]; n = len(M); d = Fr(1)
    for i in range(n):
        p = next((k for k in range(i, n) if M[k][i] != 0), None)
        if p is None: return Fr(0)
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for k in range(i + 1, n):
            f = M[k][i] / M[i][i]
            M[k] = [a - f * b for a, b in zip(M[k], M[i])]
    return d
def qf(G, x): return sum(G[i][j] * x[i] * x[j] for i in range(len(x)) for j in range(len(x)))
def bil(G, x, y): return sum(G[i][j] * x[i] * y[j] for i in range(len(x)) for j in range(len(y)))
def as_int(M):
    assert all(Fr(x).denominator == 1 for r in M for x in r)
    return [[int(x) for x in r] for r in M]
R = [[Fr(x, 2) for x in r] for r in TWO_R]
M0 = as_int(lin(Fr(1, 4), A105, Fr(-1, 4), X)); M1 = as_int(lin(Fr(1, 4), A105, Fr(7, 4), X))
N0 = as_int(mul(T(R), mul(M0, R))); N1 = as_int(mul(T(R), mul(M1, R)))
def window_grams(p):
    """Gram matrices of L1 and L2 at the window ray p = (u, v) (undivided)."""
    u, v = p
    return lin(u, M0, v, M1), lin(u, N0, v, N1)
def slope(p): return Fr(7 * p[1] - p[0], p[0] + p[1])

def enum_all(G, bound):
    """All nonzero x in Z^n with G[x] <= bound, both signs (exact Fincke-Pohst)."""
    n = len(G); L = [[Fr(x) for x in r] for r in G]; D = []
    for i in range(n):
        assert L[i][i] > 0, 'not positive definite'
        D.append(L[i][i])
        for j in range(i + 1, n):
            for k in range(i + 1, n): L[j][k] -= L[j][i] * L[i][k] / L[i][i]
        for j in range(i + 1, n): L[i][j] /= L[i][i]
    x = [0] * n; out = []
    def go(i, s):
        if i < 0:
            if any(x): out.append(tuple(x))
            return
        c = sum((L[i][j] * x[j] for j in range(i + 1, n)), Fr(0))
        rem = (bound - s) / D[i]
        if rem < 0: return
        rt = math.sqrt(float(rem))
        for a in range(math.floor(-c - rt) - 1, math.ceil(-c + rt) + 2):
            val = s + D[i] * (a + c) ** 2
            if val <= bound:
                x[i] = a; go(i - 1, val)
        x[i] = 0
    go(n - 1, Fr(0))
    return out
def half(vs): return [v for v in vs if v > tuple(-a for a in v)]
def pair_counts(G, bound): return Counter(qf(G, v) for v in half(enum_all(G, bound)))
def iso_maps(G1, G2, limit=None):
    """All integral T (columns y_j) with y_i^T G1 y_j = G2[i][j] and det T = +-1 (isometries lattice 2 -> lattice 1)."""
    n = len(G1); top = max(G2[j][j] for j in range(n)); byn = {}
    for v in enum_all(G1, top): byn.setdefault(qf(G1, v), []).append(v)
    cand = [byn.get(G2[j][j], []) for j in range(n)]
    found = []; cur = []
    def go(j):
        if limit is not None and len(found) >= limit: return
        if j == n:
            if abs(det(T(cur))) == 1: found.append([list(c) for c in cur])
            return
        for y in cand[j]:
            if all(bil(G1, cur[i], y) == G2[i][j] for i in range(j)):
                cur.append(y); go(j + 1); cur.pop()
    go(0)
    return found

class Unresolved(Exception): pass
def scalar_inverse(P, Q, cap):
    """All classes of rank-four lattices with the counts of P through `cap` (successive minima, saturation by the
    determinant, complete isometry tests against the members P, Q).  Raises Unresolved for a Gram that matches every
    count through the cap but is isometric to neither member, and AssertionError if the cap is too small."""
    supply = pair_counts(P, cap); dP = det(P)
    st = Counter(); found = Counter(); rejects = []
    def classify(G):
        for idx, Tg in enumerate((P, Q)):
            if iso_maps(Tg, G, limit=1): return idx
        return None
    def grow(G):
        k = len(G); st['nodes%d' % k] += 1
        used = pair_counts(G, cap) if k else Counter()
        if used - supply: st['oversupply'] += 1; return
        resid = supply - used
        assert resid, 'empty residual: cap too small'
        t = min(resid)
        if k and t < G[-1][-1]: st['order'] += 1; return
        assert not k or t + 2 * G[-1][-1] <= cap, 'cap too small'
        rset = set(resid); opts = []
        for i in range(k):
            m = t + G[i][i]
            opts.append(sorted({Fr(m - f, 2) for f in rset if t <= f <= m and (2 * m - f) in rset}))
        for g in product(*opts):
            for sg in product(*[(1, -1) if x else (1,) for x in g]):
                row = [x * y for x, y in zip(g, sg)]
                if next((x for x in row if x != 0), 0) < 0: continue
                G2 = [list(r) + [row[i]] for i, r in enumerate(G)] + [row + [t]]
                if det(G2) <= 0: continue
                if any(qf(G2, list(w) + [1]) < t for w in product((-1, 0, 1), repeat=k)): st['short'] += 1; continue
                if k + 1 < 4: grow(G2); continue
                st['complete'] += 1
                if det(G2) != dP: continue
                st['det_ok'] += 1
                c = classify(G2)
                if c is not None: found[c] += 1; continue
                cg = pair_counts(G2, cap)
                gap = next((n for n in sorted(set(cg) | set(supply)) if cg[n] != supply[n]), None)
                if gap is None: raise Unresolved(G2)
                st['rejected'] += 1
                rejects.append({'gram': [[str(x) for x in r] for r in G2], 'first_gap': str(gap),
                                'candidate_pairs': cg[gap], 'model_pairs': supply[gap]})
    grow([])
    assert found[0] > 0, 'self-check: the model was not reconstructed'
    PQ = bool(iso_maps(P, Q, limit=1))
    assert (found[1] > 0) == (not PQ), 'self-check: the second member'
    return {'classes': 1 if PQ else 2, 'stats': dict(st), 'mapped_to': {str(k): v for k, v in found.items()},
            'rejected': rejects}

def coverage(full_json_path):
    """Self-test of the interval search from its stored placements (pencil/FULL.json, key 'symbolic').
    Each member is a rival of itself with exact formal profiles, so the closed parameter intervals of the
    placements mapped to member j must tile the closed window for j = 0 and j = 1.  A gap is a lost branch:
    removing the minus sign of new inner products, for example, leaves the run silent but opens gaps."""
    data = json.load(open(full_json_path, encoding='utf-8'))
    def x(p): return Fr(p[1], p[0] + p[1])
    out = {}
    for j in (0, 1):
        iv = sorted(tuple(sorted((x(a), x(b)))) for (a, b), H, jj, Tm in data['symbolic'] if jj == j)
        merged = []
        for a, b in iv:
            if merged and a <= merged[-1][1]: merged[-1][1] = max(merged[-1][1], b)
            else: merged.append([a, b])
        tiles = bool(merged) and merged[0][0] == 0 and merged[-1][1] == 1 and len(merged) == 1
        assert tiles, ('coverage gap for member', j, [[str(8 * a - 1), str(8 * b - 1)] for a, b in merged])
        out['member %d' % (j + 1)] = {'placements': len(iv), 'covers': '[-1, 7]'}
    return out

def run(scalar=True, full_json=None):
    out = {}
    if full_json is not None:
        out['coverage'] = coverage(full_json)
    for name, c in CONTROLS.items():
        P, Q = window_grams(c['ray'])
        n = len(iso_maps(P, Q))
        assert n == c['isometries'], (name, n)
        e = {'ray': list(c['ray']), 'slope': str(slope(c['ray'])), 'det': str(det(P)), 'isometries': n}
        if scalar:
            s = scalar_inverse(P, Q, 28 * sum(c['ray']))
            assert s['classes'] == c['classes'], (name, s['classes'])
            e['classes'] = s['classes']; e['scalar_stats'] = s['stats']
        out[name] = e
    s0, t0 = OUTSIDE['st']
    Go = lin(s0, A105, t0, X); Gr = lin(OUTSIDE['reduced_st'][0], A105, OUTSIDE['reduced_st'][1], X)
    assert mul(T(U), mul(Go, U)) == Gr, 'outside: pullback by U'
    P5, _ = window_grams(OUTSIDE['reduced_ray'])
    assert [[Fr(x) for x in r] for r in Gr] == lin(Fr(1, 2), P5, 0, P5), 'outside: reduced window ray'
    Qo = as_int(mul(T(R), mul(Go, R)))
    n = len(iso_maps(Go, Qo)); assert n == OUTSIDE['isometries'], ('outside', n)
    e = {'st': list(OUTSIDE['st']), 'slope': str(Fr(t0, s0)), 'reduced_slope': '11/3', 'isometries': n}
    if scalar:
        s = scalar_inverse(Go, Qo, OUTSIDE['cap'])
        assert s['classes'] == OUTSIDE['classes'], ('outside', s['classes'])
        e['classes'] = s['classes']; e['scalar_stats'] = s['stats']
    out['outside r=-12/5'] = e
    P, Q = window_grams(FOIL_EXPECT['ray'])
    assert P == lin(1, A105, 5, X) and det(FOIL) == det(P) == FOIL_EXPECT['det'], 'foil: determinant'
    b = FOIL_EXPECT['bound']
    cf = Counter(qf(FOIL, v) for v in enum_all(FOIL, b)); cm = Counter(qf(P, v) for v in enum_all(P, b))
    cq = Counter(qf(Q, v) for v in enum_all(Q, b))
    gap = min(n for n in set(cf) | set(cm) if cf[n] != cm[n])
    assert (gap, cf[gap], cm[gap]) == (FOIL_EXPECT['first_gap'], FOIL_EXPECT['foil_count'], FOIL_EXPECT['member_count']), 'foil: gap'
    assert cm == cq, 'foil: the two members disagree through the bound'
    out['foil (1,3)'] = {'det': int(det(FOIL)), 'first_gap': gap, 'foil_vectors': cf[gap], 'member_vectors': cm[gap]}
    return out

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    try:
        print(json.dumps({'status': 'PASS', 'controls': run(scalar='--no-scalar' not in sys.argv,
                                                             full_json=args[0] if args else None)}, indent=1))
    except AssertionError as exc:
        print(json.dumps({'status': 'FAIL', 'reason': repr(exc)})); sys.exit(1)
