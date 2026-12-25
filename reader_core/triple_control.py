"""Short three-class trace-of-square control, row-map equality proof, and two-shell witnesses.

Standard library only; assertions required. No compiler needed.
"""
from __future__ import annotations

import math
from fractions import Fraction
from itertools import product
from typing import Any

S0 = (
    (0, -1, -1, -1),
    (1, 0, 1, -1),
    (1, -1, 0, 1),
    (1, 1, -1, 0),
)

# Each row: (label, w, w_prime, repeated_sign, unimodular_row_map, expected_J70, expected_det_div6)
EXCEPTIONAL_ROWS = (
    (
        "I",
        (1, 10, 46, 115),
        (2, 5, 23, 230),
        -1,
        ((-1, 1, 1, 0), (2, 0, 0, -1), (-3, 0, 0, 1), (0, 3, 2, -1)),
        (165550, 163434, 158384, 163434),
        846400,
    ),
    (
        "II",
        (1, 22, 34, 187),
        (2, 11, 17, 374),
        1,
        ((0, -1, 0, 0), (1, -1, 0, 0), (-3, 0, -1, -1), (0, 3, 1, 0)),
        (21808, 30500, 21808, 21776),
        2238016,
    ),
    (
        "III",
        (1, 28, 52, 91),
        (4, 7, 13, 364),
        -1,
        ((-1, 1, 1, 0), (2, 0, 0, -1), (-1, 0, 0, 1), (0, 1, 2, -1)),
        (51036, 50068, 50388, 50068),
        2119936,
    ),
)

# Expected two-shell absolute inner products in class order (0, 1, 2) on G/6
EXPECTED_TWO_SHELL = {
    "I": ((24, 46, (10, 10, 2)), (30, 40, (10, 14, 14))),
    "II": ((40, 42, (2, 6, 2)), (24, 70, (2, 2, 6))),
    "III": ((30, 56, (6, 10, 10)), (24, 70, (10, 10, 6))),
}


def _mat_mul(A, B):
    return tuple(
        tuple(sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0])))
        for i in range(len(A))
    )


def _mat_T(A):
    return tuple(tuple(A[j][i] for j in range(len(A))) for i in range(len(A[0])))


def _det(M):
    if not M:
        return 1
    return sum(((-1) ** c) * M[0][c] * _det([r[:c] + r[c + 1 :] for r in M[1:]]) for c in range(len(M)))


def basis_mat(eps: int):
    assert eps in (1, -1)
    return tuple(tuple(S0[i][j] + (3 * eps if i == j else 0) for j in range(4)) for i in range(4))


def gram_div6(w, eps: int):
    B = basis_mat(eps)
    BD = tuple(tuple(B[i][j] * w[j] for j in range(4)) for i in range(4))
    G = _mat_mul(BD, _mat_T(B))
    assert all(x % 6 == 0 for r in G for x in r)
    return tuple(tuple(x // 6 for x in r) for r in G)


def enumerate_pairs_ambient(w, eps: int, cutoff: int):
    """Enumerate one representative per antipodal pair of squared length <= cutoff in G_eps(w)/6."""
    B = basis_mat(eps)
    lims = [math.isqrt((6 * cutoff) // wi) for wi in w]
    found = []
    for x in product(*(range(-L, L + 1) for L in lims)):
        if x <= (0, 0, 0, 0):
            continue
        q = sum(wi * xi * xi for wi, xi in zip(w, x))
        if q > 6 * cutoff:
            continue
        if any(sum(xi * bij for xi, bij in zip(x, row)) % 12 != 0 for row in B):
            continue
        assert q % 6 == 0
        found.append((q // 6, x))
    found.sort()
    return found


def enumerate_pairs_basis(G, cutoff: int):
    """Enumerate one representative per antipodal pair in lattice-basis coordinates via exact LDL^T."""
    L = [[Fraction(v) for v in row] for row in G]
    D = []
    for i in range(4):
        d = L[i][i]
        assert d > 0
        D.append(d)
        for j in range(i + 1, 4):
            for k in range(i + 1, 4):
                L[j][k] -= L[j][i] * L[i][k] / d
        for j in range(i + 1, 4):
            L[i][j] /= d
    z = [0] * 4
    out = []

    def rec(i: int, acc: Fraction):
        if i < 0:
            t = tuple(z)
            if t > (0, 0, 0, 0):
                n = sum(t[a] * G[a][b] * t[b] for a in range(4) for b in range(4))
                assert n == acc and 0 < n <= cutoff
                out.append((n, t))
            return
        shift = sum((z[j] * L[i][j] for j in range(i + 1, 4)), Fraction(0))
        rem = (cutoff - acc) / D[i]
        if rem < 0:
            return
        sd, sn = shift.denominator, shift.numerator
        rad = math.isqrt(int(rem * sd * sd))
        lo = -((rad + sn) // sd)
        hi = (rad - sn) // sd
        for a in range(lo, hi + 1):
            z[i] = a
            rec(i - 1, acc + D[i] * (a + shift) ** 2)

    rec(3, Fraction(0))
    out.sort()
    return out


def j_outer_trace(w, vecs) -> int:
    """J = Tr((sum_{x in R} y_x y_x^T)^2) = sum_{x,y in R} <x,y>^2 in exact arithmetic."""
    M = [[0] * 4 for _ in range(4)]
    for x in vecs:
        for i in range(4):
            xi = x[i]
            for j in range(4):
                M[i][j] += xi * x[j]
    total = 0
    for i in range(4):
        for j in range(4):
            total += w[i] * w[j] * M[i][j] * M[i][j]
    assert total % 36 == 0
    return total // 36


def j_gram_basis(G, zvecs) -> int:
    """J computed in lattice-basis coordinates as Tr((G sum_{u in R} u u^T)^2)."""
    S = [[sum(u[i] * u[j] for u in zvecs) for j in range(4)] for i in range(4)]
    GS = [[sum(G[i][k] * S[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
    return sum(sum(GS[i][k] * GS[k][i] for k in range(4)) for i in range(4))


def _class_labels(rep_sign: int) -> tuple[int, int, int, int]:
    # Order (+, -, +', -')
    return (0, 1, 2, 1) if rep_sign == -1 else (0, 1, 0, 2)


def run_example(print_text: bool = True) -> dict[str, Any]:
    """Run the short three-class control, row-map checks, scale separation, and cutoff-69 warning."""
    if not __debug__:
        raise RuntimeError("Assertions are required; run without -O or -OO.")
    rows_out = []
    dets = set()
    mins = set()
    for label, w, wp, rep_sign, U, expected_j70, expected_det in EXCEPTIONAL_ROWS:
        # Duality relation w_i * w'_{5-i} = constant
        assert len({w[i] * wp[3 - i] for i in range(4)}) == 1
        # Unimodular row map proving the repeated class (same sign)
        assert abs(_det(U)) == 1
        G_rep = gram_div6(w, rep_sign)
        G_rep_p = gram_div6(wp, rep_sign)
        assert _mat_mul(_mat_mul(U, G_rep), _mat_T(U)) == G_rep_p
        # Determinant and minimum separate the three spectra up to common scale
        d = _det(gram_div6(w, 1))
        assert d == expected_det == 16 * math.prod(w) == 16 * math.prod(wp)
        dets.add(d)

        # Enumerate all four presentations (+, -, +', -') at cutoff 70 and 69
        presentations = ((w, 1), (w, -1), (wp, 1), (wp, -1))
        amb_all = []
        bas_all = []
        j70 = []
        j69 = []
        for ww, eps in presentations:
            G = gram_div6(ww, eps)
            amb = enumerate_pairs_ambient(ww, eps, 70)
            bas = enumerate_pairs_basis(G, 70)
            assert [n for n, _ in amb] == [n for n, _ in bas]
            assert amb[0][0] == 24
            mins.add(amb[0][0])
            j_a = j_outer_trace(ww, [x for _, x in amb])
            j_b = j_gram_basis(G, [z for _, z in bas])
            assert j_a == j_b
            j70.append(j_a)
            j_a69 = j_outer_trace(ww, [x for n, x in amb if n <= 69])
            j_b69 = j_gram_basis(G, [z for n, z in bas if n <= 69])
            assert j_a69 == j_b69
            j69.append(j_a69)
            amb_all.append((ww, amb))
            bas_all.append((G, bas))

        # Common shell sequence across all four presentations through 70
        seq0 = [n for n, _ in amb_all[0][1]]
        assert all([n for n, _ in a] == seq0 for _, a in amb_all)
        assert tuple(j70) == expected_j70
        assert len(set(j70)) == 3
        # Repeated value agrees with the explicit unimodular map
        i1, i2 = (0, 2) if rep_sign == 1 else (1, 3)
        assert j70[i1] == j70[i2]
        # Short cutoff 69 fails to separate all three classes (demonstrates short-prefix insufficiency)
        assert len(set(j69)) < 3

        # Two-shell witnesses in class order (0, 1, 2)
        labels = _class_labels(rep_sign)
        class_rep_idx = {c: labels.index(c) for c in (0, 1, 2)}
        shell_checks = []
        for s1, s2, expected_prods in EXPECTED_TWO_SHELL[label]:
            got = []
            for c in (0, 1, 2):
                ww, amb = amb_all[class_rep_idx[c]]
                v1 = [x for n, x in amb if n == s1]
                v2 = [x for n, x in amb if n == s2]
                assert len(v1) == 1 and len(v2) == 1
                ip6 = sum(a * b * wi for a, b, wi in zip(v1[0], v2[0], ww))
                assert ip6 % 6 == 0
                got.append(abs(ip6 // 6))
            assert tuple(got) == expected_prods, (label, s1, s2, got, expected_prods)
            shell_checks.append({"norms": [s1, s2], "abs_inner_products": got})

        rows_out.append({
            "row": label,
            "w": list(w),
            "w_prime": list(wp),
            "det_div6": d,
            "min_div6": 24,
            "antipodal_pairs_le_70": len(seq0),
            "class_labels_pm_pm_prime": list(labels),
            "repeated_sign": rep_sign,
            "J_cutoff_70": j70,
            "J_cutoff_69": j69,
            "distinct_J70": len(set(j70)),
            "distinct_J69": len(set(j69)),
            "two_shell_witnesses": shell_checks,
        })

    assert len(dets) == 3 and mins == {24}

    if print_text:
        print("Three exceptional Conway-Sloane spectra (Gram scale G_eps(w)/6, common minimum 24):")
        print("Row | w                 | w'                | det(G/6) | pairs<=70 | J(+, -, +', -') at 70          | distinct@69")
        for r in rows_out:
            print(
                f"{r['row']:3s} | {str(tuple(r['w'])):17s} | {str(tuple(r['w_prime'])):17s} "
                f"| {r['det_div6']:8d} | {r['antipodal_pairs_le_70']:9d} | {str(tuple(r['J_cutoff_70'])):30s} | {r['distinct_J69']}/3 (fails)"
            )
        print("Distinct determinants at minimum 24 prove the three spectra are inequivalent up to common scale.")
        print("Equal J never proves isometry; explicit unimodular row maps (det +/-1) prove the repeated classes.")
        print("All three rows lose class separation at cutoff 69 (short prefixes cannot prove exhaustion).")

    return {
        "rows": rows_out,
        "distinct_spectra_up_to_scale": 3,
        "common_minimum_div6": 24,
        "determinants_div6": [r["det_div6"] for r in rows_out],
    }
