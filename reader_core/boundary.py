"""Boundary checker: the reduction of unbounded ratios to the seven closed boxes (paper Sec. 4), exactly.

Standard library only, exact rationals.  python -I -B boundary.py [--fault NAME] [--json OUT] [--table OUT]

Coordinates: sorted positive weights a<=b<=c<=d, A=b/a, B=c/b, S=d/c (all >= 1).  Duality maps (A,B,S) to (S,B,A).
Checked here:
  (1) facts about the kernel T (weights a,b,c) used by the caps: five vectors lie in T, the triples used are
      independent (|det| = 144), and the numerator lattice N = 12 T^* (standard pairing) has no nonzero vector of
      squared Euclidean length 1 or 2, minimum 3, and (0,0,n) in N iff 6 | n;
  (2) one certificate per cap rule: on the simplicial cone {a >= 0, b >= A0 a, c >= B0 b} the rule's bound
      3*s3(T) <= 3*max(norms of an explicit independent triple) <= kappa*c and the dual-step bound
      min(48c, max(4c,144b)) <= kappa*c hold at the three extreme rays, hence on the cone (linearity);
      so S > kappa (strict) gives d > 3 s3(T) and d > the dual-step bound, the hypotheses of the height step,
      and kappa >= 38/3 gives 3d > 38c for the translate lemma (height lemma, paper Sec. 4);
      equality attained at a ray is recorded: then S > kappa cannot be weakened to S >= kappa by this certificate;
  (3) a cell decomposition of [1,inf)^3 by all breakpoints (points and open intervals in each coordinate); every
      covering set below is a finite union of products of intervals with breakpoint ends, so it either contains a
      cell or misses it; every cell must be covered by (a) a cap rule directly or on the dual, (b) one of the two
      projection ranges, or (c) one of the seven closed boxes in either orientation.
A cap rule proves nothing by itself: it says the height theorem (with its ternary premise) applies.
"""
import argparse
from fractions import Fraction as F
from itertools import product
import json
import sys

# ---------------------------------------------------------------- inputs (from the paper, Sections 3 and 4)
# paper Table 3 (the seven boxes): region -> (A interval, B interval, S interval), closed
BOXES = {
    1: ((F(1), F(8)), (F(1), F(5)), (F(1), F(144))),
    2: ((F(8), F(62)), (F(1), F(5)), (F(8), F(62))),
    3: ((F(1), F(48)), (F(9, 2), F(6)), (F(1), F(48))),
    4: ((F(1), F(36)), (F(6), F(9)), (F(1), F(36))),
    5: ((F(1), F(24)), (F(9), F(12)), (F(1), F(24))),
    6: ((F(1), F(18)), (F(12), F(36)), (F(1), F(18))),
    7: ((F(1), F(2)), (F(1), F(108)), (F(1), F(2))),
}
# paper Sec. 4 (cap rules of the height step).  name: (B0, A0, kappa, triple, dual-step term)
# meaning: if B >= B0 and A >= A0 and S > kappa then the height step applies (directly); on the dual, swap A and S.
CAPS = {
    'C144': (F(1), F(1), F(144), 'basis', '48c'),
    'C62': (F(1), F(8), F(62), 'b12', '48c'),
    'C48': (F(9, 2), F(1), F(48), 'b66', 'max'),
    'C36': (F(6), F(1), F(36), 'b66', 'max'),
    'C24': (F(9), F(1), F(24), 'b66', 'max'),
    'C18': (F(12), F(1), F(18), 'b66', 'max'),
    'C14': (F(36), F(1), F(14), 'b66', 'max'),
}
TRIPLES = {
    'basis': [(-4, 2, 2), (2, -4, 2), (4, 4, 4)],
    'b66': [(-4, 2, 2), (2, -4, 2), (6, 6, 0)],
    'b12': [(-4, 2, 2), (2, -4, 2), (12, 0, 0)],
}
# paper Sec. 4, middle-ratio theorem (with 1 <= A,S <= 14): (B strictly above, max(A,S) condition)
PROJ = [('P1', F(36), 'ge2'), ('P2', F(108), 'lt2')]
PROJ_AS_MAX = F(14)

FAULTS = {
    'none': 'no fault',
    'box7_open_top': 'box 7 B-interval [1,108) instead of [1,108] (a strict boundary moved): expect a gap at B = 108',
    'cap_weak': 'cap rule C48 used with S >= 48 instead of S > 48: expect the strictness assertion to fail',
    'box6_open_top': 'box 6 B-interval [12,36) instead of [12,36]: expect a gap at B = 36',
    'proj_weak': 'projection range P1 claimed for B >= 36: expect the derived strictness assertion (r/d = 1 at (1,36,2)) to fail',
}


# ---------------------------------------------------------------- (1) facts about T and its dual numerators
def in_T(k):
    return all(x % 2 == 0 for x in k) and k[0] % 6 == k[1] % 6 == k[2] % 6 and sum(k) % 12 == 0


def det3(u, v, w):
    return (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


def inv3(m):
    d = F(det3(*m))
    a, b, c = m
    cof = [[(b[1] * c[2] - b[2] * c[1]), -(a[1] * c[2] - a[2] * c[1]), (a[1] * b[2] - a[2] * b[1])],
           [-(b[0] * c[2] - b[2] * c[0]), (a[0] * c[2] - a[2] * c[0]), -(a[0] * b[2] - a[2] * b[0])],
           [(b[0] * c[1] - b[1] * c[0]), -(a[0] * c[1] - a[1] * c[0]), (a[0] * b[1] - a[1] * b[0])]]
    return [[F(cof[i][j]) / d for j in range(3)] for i in range(3)]


def check_T_facts():
    out = {}
    # index of T in Z^3 by counting residues mod 12
    count = sum(1 for k in product(range(12), repeat=3) if in_T(k))
    assert 12 ** 3 % count == 0
    out['index_T'] = 12 ** 3 // count
    assert out['index_T'] == 144
    for name, tr in TRIPLES.items():
        for k in tr:
            assert in_T(k), (name, k)
        assert abs(det3(*tr)) == 144, (name, det3(*tr))
    out['triples_det'] = {name: det3(*tr) for name, tr in TRIPLES.items()}
    # dual numerators: rows of 12 * (M^{-1})^T for the basis M
    M = TRIPLES['basis']
    Minv = inv3(M)
    dual_rows = [[12 * Minv[j][i] for j in range(3)] for i in range(3)]   # rows of (M^{-1})^T scaled
    for r in dual_rows:
        assert all(x.denominator == 1 for x in r)
    N = [tuple(int(x) for x in r) for r in dual_rows]
    # pairing check: M N^T = 12 I
    for i in range(3):
        for j in range(3):
            assert sum(M[i][t] * N[j][t] for t in range(3)) == (12 if i == j else 0)
    assert abs(det3(*N)) == 12
    # N equals the congruence lattice {n : n1=n2=n3 mod 2, n1+n2+n3 = 0 mod 3} (index 12, contains the rows)
    cong = lambda n: n[0] % 2 == n[1] % 2 == n[2] % 2 and sum(n) % 3 == 0
    for r in N:
        assert cong(r)
    assert sum(1 for n in product(range(6), repeat=3) if cong(n)) * 12 == 6 ** 3
    # minima and the pure-third-component rule, by the congruence description
    small = [n for n in product(range(-4, 5), repeat=3) if n != (0, 0, 0) and cong(n)]
    sq = sorted(set(sum(x * x for x in n) for n in small))
    assert 1 not in sq and 2 not in sq and sq[0] == 3
    assert all(cong((0, 0, m)) == (m % 6 == 0) for m in range(-24, 25))
    out['dual_numerators'] = N
    out['dual_min_sq'] = sq[0]
    return out


# ---------------------------------------------------------------- (2) cap certificates on cones
def norm(w, k):
    return w[0] * k[0] ** 2 + w[1] * k[1] ** 2 + w[2] * k[2] ** 2


def cap_certificate(name, B0, A0, kappa, triple, dual):
    rays = [(F(0), F(0), F(1)), (F(0), F(1), B0), (F(1), A0, A0 * B0)]
    rec = dict(rule=name, B0=str(B0), A0=str(A0), kappa=str(kappa), triple=TRIPLES[triple], dual_term=dual,
               rays=[[str(x) for x in r] for r in rays], equality_at=[])
    # paper Sec. 4: after kernel recovery the translate lemma needs 3d >= 38c; S > kappa >= 38/3 gives it
    assert 3 * kappa >= 38, (name, kappa)
    for r in rays:
        c = r[2]
        for k in TRIPLES[triple]:
            lhs = 3 * norm(r, k)
            assert lhs <= kappa * c, (name, r, k, lhs, kappa * c)
            if lhs == kappa * c and c > 0:
                rec['equality_at'].append(dict(ray=[str(x) for x in r], vector=k))
        if dual == '48c':
            terms = [48 * c]
        else:   # max(4c, 144b) is an upper bound for min(48c, max(4c,144b))
            terms = [4 * c, 144 * r[1]]
        for t in terms:
            assert t <= kappa * c, (name, r, t)
    return rec


# ---------------------------------------------------------------- (3) cells and covering sets
class Atom:
    """a point {p} or an open interval (lo, hi) with hi = None for +infinity"""
    def __init__(self, lo, hi=None, point=False):
        self.lo, self.hi, self.point = lo, hi, point

    def within(self, lo, hi, lo_closed=True, hi_closed=True):
        """is the atom contained in the interval with the given ends (hi None = +inf)?"""
        if self.point:
            p = self.lo
            ok_lo = p > lo or (lo_closed and p == lo)
            ok_hi = hi is None or p < hi or (hi_closed and p == hi)
            return ok_lo and ok_hi
        ok_lo = self.lo >= lo
        if hi is None:
            return ok_lo
        if self.hi is None:
            return False
        return ok_lo and self.hi <= hi

    def __repr__(self):
        if self.point:
            return str(self.lo)
        return '(%s,%s)' % (self.lo, 'inf' if self.hi is None else self.hi)


def atoms(breaks):
    breaks = sorted(set(breaks))
    out = []
    for i, p in enumerate(breaks):
        out.append(Atom(p, point=True))
        out.append(Atom(p, breaks[i + 1] if i + 1 < len(breaks) else None))
    return out


def ends(iv):
    """an interval as (lo, hi) closed, or (lo, hi, lo_closed, hi_closed)"""
    return iv if len(iv) == 4 else (iv[0], iv[1], True, True)


def box_covers(box, A, B, S):
    out = True
    for atom, iv in zip((A, B, S), box):
        lo, hi, lc, hc = ends(iv)
        out = out and atom.within(lo, hi, lo_closed=lc, hi_closed=hc)
    return out


def cap_covers(rule, A, B, S, weak=False):
    B0, A0, kappa = rule[0], rule[1], rule[2]
    return B.within(B0, None) and A.within(A0, None) and S.within(kappa, None, lo_closed=weak)


def proj_covers(p, A, B, S, weak=False):
    name, Bmin, cond = p
    if not (B.within(Bmin, None, lo_closed=weak) and A.within(F(1), PROJ_AS_MAX) and S.within(F(1), PROJ_AS_MAX)):
        return False
    if cond == 'ge2':
        return A.within(F(2), None) or S.within(F(2), None)
    return A.within(F(1), F(2), hi_closed=False) and S.within(F(1), F(2), hi_closed=False)


def covering(A, B, S, boxes, caps, weak_caps, weak_proj):
    how = []
    for n, r in caps.items():
        if cap_covers(r, A, B, S, weak=(n in weak_caps)):
            how.append('height ' + n)
        if cap_covers(r, S, B, A, weak=(n in weak_caps)):
            how.append('dual height ' + n)
    for p in PROJ:
        if proj_covers(p, A, B, S, weak=(p[0] in weak_proj)):
            how.append('projection ' + p[0])
    for i, bx in boxes.items():
        if box_covers(bx, A, B, S):
            how.append('box %d' % i)
        if box_covers(bx, S, B, A):
            how.append('box %d dual' % i)
    return how


def check(fault='none'):
    assert fault in FAULTS, fault
    boxes = dict(BOXES)
    caps = dict(CAPS)
    weak_caps, weak_proj = set(), set()
    if fault == 'box7_open_top':
        (a, (bl, bh), sv) = boxes[7]
        boxes[7] = (a, (bl, bh, True, False), sv)        # [1,108) : the face B = 108 is no longer in box 7
    if fault == 'box6_open_top':
        (a, (bl, bh), sv) = boxes[6]
        boxes[6] = (a, (bl, bh, True, False), sv)        # [12,36)
    if fault == 'cap_weak':
        weak_caps.add('C48')
    if fault == 'proj_weak':
        weak_proj.add('P1')
    result = dict(fault=fault, fault_text=FAULTS[fault])
    result['T_facts'] = check_T_facts()
    certs = [cap_certificate(n, *r) for n, r in caps.items()]
    result['cap_certificates'] = certs
    # strictness assertions: a cap whose certificate attains equality must be strict; P1, P2 must be strict
    for cert in certs:
        if cert['equality_at']:
            assert cert['rule'] not in weak_caps, ('strictness', cert['rule'], cert['equality_at'][0])
    result['projection_strictness'] = projection_strictness()
    for name in weak_proj:
        ev = result['projection_strictness'][name]
        assert not ev['equality_on_face'], ('strictness', name, ev)
    # the cover
    Abreaks = [F(x) for x in (1, 2, 8, 14, 18, 24, 36, 48, 62, 144)]
    Bbreaks = [F(1), F(9, 2), F(5), F(6), F(9), F(12), F(36), F(108)]
    for _, bx in boxes.items():
        Abreaks += [bx[0][0], bx[0][1], bx[2][0], bx[2][1]]
        Bbreaks += [bx[1][0], bx[1][1]]
    assert all(b in Bbreaks for b in (F(36), F(108)))
    for r in caps.values():
        Bbreaks.append(r[0]); Abreaks += [r[1], r[2]]
    for p in PROJ:
        Bbreaks.append(p[1])
    Aat, Bat = atoms(Abreaks), atoms(Bbreaks)
    cells, gaps, faces = 0, [], []
    for A in Aat:
        for B in Bat:
            for S in Aat:
                cells += 1
                how = covering(A, B, S, boxes, caps, weak_caps, weak_proj)
                if not how:
                    gaps.append([repr(A), repr(B), repr(S)])
                if A.point or B.point or S.point:
                    faces.append(dict(A=repr(A), B=repr(B), S=repr(S), covered_by=how))
    result['cells'] = cells
    result['gaps'] = gaps
    result['face_cells'] = len(faces)
    assert not gaps, ('gap', gaps[:5])
    result['faces'] = faces
    return result


def projection_strictness():
    """The plane recognition of the middle-ratio theorem (paper Sec. 4) needs rs < 1 and r/d < 1,
    r = 36(a+b), s = (1/c+1/d)/4.  With a = 1, b = A,
    c = AB, d = ABS: r/d = 36(1+A)/(ABS), rs = 9(1+A)(1+1/S)/(AB), both decreasing in A, S and B.  In range P1
    the polarity choice gives S >= 2, so the worst point is A = 1, S = 2; in P2 (max(A,S) < 2) the worst is
    A = S = 1.  Equality on the face B = Bmin shows that the stated strict inequality cannot be weakened there."""
    def rd(A, B, S):
        return F(36) * (1 + A) / (A * B * S)
    def rs(A, B, S):
        return F(9) * (1 + A) * (1 + 1 / S) / (A * B)
    out = {}
    # P1 worst point A=1, S=2; check monotonicity samples exactly
    for A in (F(1), F(3, 2), F(2), F(14)):
        for S in (F(2), F(3), F(14)):
            assert rd(A, F(36), S) <= rd(F(1), F(36), F(2)) and rs(A, F(36), S) <= rs(F(1), F(36), F(2))
    out['P1'] = dict(point='A=1,B=36,S=2 (weights 1,1,36,72)', r_over_d=str(rd(F(1), F(36), F(2))),
                     rs=str(rs(F(1), F(36), F(2))), equality_on_face=(rd(F(1), F(36), F(2)) == 1),
                     bound_for_B_gt_36='r/d <= 36/B < 1 and rs <= 27/B < 1')
    out['P2'] = dict(point='A=1,B=108,S=1 (weights 1,1,108,108)', r_over_d=str(rd(F(1), F(108), F(1))),
                     rs=str(rs(F(1), F(108), F(1))), equality_on_face=False,
                     note='Sec. 1 conditions hold strictly at B = 108; B > 108 is the stated hypothesis; '
                          'the face B = 108 is covered by closed box 7')
    assert out['P1']['equality_on_face']
    assert rd(F(1), F(108), F(1)) < 1 and rs(F(1), F(108), F(1)) < 1
    return out


BOX_PAIRS_NOTE = 'pairwise intersections of the seven boxes in the stated orientation; box 1 also dual'


def box_intersections():
    out = []
    keys = sorted(BOXES)
    def inter(x, y):
        lo, hi = max(x[0], y[0]), min(x[1], y[1])
        return (lo, hi) if lo <= hi else None
    for i in keys:
        for j in keys:
            if j <= i:
                continue
            for dual in (False, True):
                bi = BOXES[i]
                bj = BOXES[j] if not dual else (BOXES[j][2], BOXES[j][1], BOXES[j][0])
                if dual and BOXES[j][0] == BOXES[j][2]:
                    continue
                parts = [inter(bi[t], bj[t]) for t in range(3)]
                if all(parts):
                    out.append(dict(boxes=[i, j], second_dual=dual,
                                    A=[str(x) for x in parts[0]], B=[str(x) for x in parts[1]],
                                    S=[str(x) for x in parts[2]]))
    return out


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument('--fault', default='none', choices=sorted(FAULTS))
    ap.add_argument('--json', default=None)
    args = ap.parse_args(argv)
    try:
        res = check(args.fault)
    except AssertionError as e:
        print('FAIL', args.fault, ':', e)
        return 1
    res['box_intersections'] = box_intersections()
    print('PASS fault=%s cells=%d face_cells=%d gaps=%d certificates=%d' % (
        args.fault, res['cells'], res['face_cells'], len(res['gaps']), len(res['cap_certificates'])))
    for cert in res['cap_certificates']:
        print('  %s B>=%s A>=%s S>%s equality at %s' % (cert['rule'], cert['B0'], cert['A0'], cert['kappa'],
              [e['ray'] for e in cert['equality_at']]))
    if args.json:
        with open(args.json, 'w', encoding='utf-8', newline='\n') as fh:
            json.dump(res, fh, indent=1, default=str)
            fh.write('\n')
    return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
