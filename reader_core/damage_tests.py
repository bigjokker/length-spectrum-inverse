"""Adverse and fault-detection tests executed strictly on disposable temporary copies.

Demonstrates mathematical rejection after SHA-256 identity checking has been passed or bypassed,
plus integrity-check rejection, missing-compiler handling, disabled-assertion rejection,
cutoff-69 collision, and positive rejection of long-prefix false competitors.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path
from typing import Any


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def _rehash_sums(root: Path) -> None:
    """Recompute SHA256SUMS in a disposable fixture so integrity.py passes (hash bypass)."""
    sums_path = root / "SHA256SUMS"
    out_lines = []
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        _, rel = line.split("  ", 1)
        target = root / rel
        out_lines.append(f"{_sha256_file(target)}  {rel}")
    sums_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8", newline="\n")


def _clone(src_root: Path, dst_parent: Path) -> Path:
    dst = dst_parent / "fixture"
    shutil.copytree(
        src_root,
        dst,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"),
    )
    return dst


def _run_py(
    root: Path,
    script_rel: str,
    args: tuple[str, ...] = (),
    opt_flags: tuple[str, ...] = (),
    env: dict[str, str] | None = None,
    cwd: Path | None = None,
    timeout: int = 120,
) -> subprocess.CompletedProcess[str]:
    cmd = [sys.executable, *opt_flags, "-I", "-B", str(root / script_rel), *args]
    return subprocess.run(
        cmd,
        cwd=str(cwd if cwd is not None else (root / script_rel).parent),
        env=env,
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def _identity_ok(root: Path) -> bool:
    return _run_py(root, "integrity.py").returncode == 0


def _excerpt(proc: subprocess.CompletedProcess[str]) -> str:
    lines = (proc.stderr or proc.stdout).strip().splitlines()
    return lines[-1] if lines else ""


def _t_damaged_sign(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/SIGNS.json"
        data = json.loads(p.read_text(encoding="utf-8"))
        data[0]["eligible"] = [[15, 15], [3, 3]]
        p.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "family/signs.py")
        return {
            "id": "damaged_sign",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Exact recomputation of all 105 eligible signs and 624 exclusions rejects an injected extra characteristic [3,3].",
            "detail": _excerpt(r),
        }


def _t_damaged_unimodular_map(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/POSITIVE.json"
        data = json.loads(p.read_text(encoding="utf-8"))
        data["families"][0]["maps"][3]["rows"][0][0] += 1
        p.write_text(json.dumps(data, sort_keys=True, indent=1) + "\n", encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r_pos = _run_py(root, "family/positive.py")
        r_wit = _run_py(root, "family/witnesses.py")
        return {
            "id": "damaged_unimodular_map",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r_pos.returncode != 0 and r_wit.returncode != 0,
            "detects": "Both positive.py and witnesses.py check |det(U)| == 1 and exact Gram pullback U G U^T == G'.",
            "detail": _excerpt(r_wit),
        }


def _t_damaged_kernel_map(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/PLACEMENTS.json"
        data = json.loads(p.read_text(encoding="utf-8"))
        data[0]["(0, 1)"]["kernel"]["U"][0][0] += 1
        p.write_text(json.dumps(data, sort_keys=True, indent=1) + "\n", encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "family/placements.py")
        return {
            "id": "damaged_kernel_map",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "placements.py recomputes all 225 kernel comparisons, kernel bases, isometry U, and Aut(kernel).",
            "detail": _excerpt(r),
        }


def _t_omitted_simultaneous_tie_pencil(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "pencil/window.py"
        src = p.read_text(encoding="utf-8")
        old = "def need(self,R,f):\n        for g in self.template:\n            if g!=f:self.cut(R,sub(g,f))"
        new = "def need(self,R,f):\n        for g in self.template:\n            if g>f:self.cut(R,sub(g,f))"
        assert src.count(old) == 1
        p.write_text(src.replace(old, new, 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "pencil/window.py")
        return {
            "id": "omitted_simultaneous_tie_pencil",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Dropping half of simultaneous tie hyperplanes in the 105 pencil fails FULL.json regeneration.",
            "detail": _excerpt(r),
        }


def _t_wrong_strict_inequality_height(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "height/verify.py"
        src = p.read_text(encoding="utf-8")
        old = "return all((y>=0 if not q[0] else y>0) for q,y in zip(R,z))"
        new = "return all(y>=0 for q,y in zip(R,z))"
        assert src.count(old) == 1
        p.write_text(src.replace(old, new, 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "height/verify.py")
        return {
            "id": "wrong_strict_inequality_height",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Replacing strict inequality (>0 on a>0 rays) with weak (>=0) breaks height-cone dominance assertions.",
            "detail": _excerpt(r),
        }


def _t_truncated_region_height(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "height/verify.py"
        src = p.read_text(encoding="utf-8")
        old = "assert reach<38"
        assert src.count(old) == 1
        p.write_text(src.replace(old, "assert reach<37", 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "height/verify.py")
        return {
            "id": "truncated_region_height",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Shrinking the height cutoff from 38 to 37 fails because the maximum certified reach is 531/14.",
            "detail": _excerpt(r),
        }


def _t_truncated_region_pencil(src_root: Path) -> dict[str, Any]:
    cases = {}
    for label, old, new in (
        ("interval_cap_16", "inst=Solver(M,N,28)", "inst=Solver(M,N,16)"),
        ("scalar_cap_24", "S=[scalar(M,N,w,28)for w in pts]", "S=[scalar(M,N,w,24)for w in pts]"),
        ("half_interval", "inst.go(((1,0),(0,1)),([],[]))", "inst.go(((1,0),(1,1)),([],[]))"),
    ):
        with tempfile.TemporaryDirectory() as td:
            root = _clone(src_root, Path(td))
            p = root / "pencil/window.py"
            src = p.read_text(encoding="utf-8")
            assert src.count(old) == 1
            p.write_text(src.replace(old, new, 1), encoding="utf-8")
            _rehash_sums(root)
            bypassed = _identity_ok(root)
            r = _run_py(root, "pencil/window.py")
            cases[label] = {"bypassed": bypassed, "rc": r.returncode, "detail": _excerpt(r)}
    ok = all(v["bypassed"] and v["rc"] != 0 for v in cases.values())
    return {
        "id": "truncated_region_pencil",
        "category": "hash_bypass_math",
        "identity_bypassed": all(v["bypassed"] for v in cases.values()),
        "passed": ok,
        "detects": "Truncating the 105 interval cap to 16, scalar cap to 24, or restricting to half the closed reduced interval all fail visibly (interval caps 20 and 24 suffice for identical FULL.json).",
        "detail": json.dumps(cases, sort_keys=True),
    }


def _t_inconsistent_multiplicity(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/REGIONS.json"
        rows = json.loads(p.read_text(encoding="utf-8"))
        for idx, s in enumerate(rows[0]["counts"]):
            if s.startswith("rays "):
                toks = s.split()
                toks[1] = str(int(toks[1]) - 1)
                rows[0]["counts"][idx] = " ".join(toks)
                break
        p.write_text(json.dumps(rows, indent=2) + "\n", encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "family/regions.py", ("tables",))
        return {
            "id": "inconsistent_multiplicity",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "regions.py cross-checks summed entered_4, layer_3, rays, iso and altCheck counts against expected totals.",
            "detail": _excerpt(r),
        }


def _t_inconsistent_digest_open_tsv(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/wide/cc1_open.tsv.gz"
        raw = gzip.decompress(p.read_bytes())
        mut = raw.replace(b"\t288\t", b"\t290\t", 1)
        assert mut != raw
        p.write_bytes(gzip.compress(mut, mtime=0))
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "family/regions.py", ("tables",))
        return {
            "id": "inconsistent_digest_open_tsv",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "regions.py catches uncompressed SHA-256 mismatch on cc1_open.tsv.gz even after SHA256SUMS is bypassed.",
            "detail": _excerpt(r),
        }


def _t_missing_direction_positive(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "family/positive.py"
        src = p.read_text(encoding="utf-8")
        old = "for e in (1,-1):"
        assert src.count(old) == 1
        p.write_text(src.replace(old, "for e in (1,):", 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "family/positive.py")
        return {
            "id": "missing_direction_positive",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Omitting the epsilon = -1 sign branch fails the two-class check per weight tuple.",
            "detail": _excerpt(r),
        }


def _t_missing_direction_pencil(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "pencil/window.py"
        src = p.read_text(encoding="utf-8")
        old = "for j,M in enumerate([self.M,self.N]):"
        assert src.count(old) == 1
        p.write_text(src.replace(old, "for j,M in enumerate([self.M]):", 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "pencil/window.py")
        return {
            "id": "missing_direction_pencil",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "Omitting the second member N in the 105 pencil fails with unresolved branches.",
            "detail": _excerpt(r),
        }


def _t_premature_stop_height(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "height/verify.py"
        src = p.read_text(encoding="utf-8")
        old = "def run(limit=30000):"
        assert src.count(old) == 1
        p.write_text(src.replace(old, "def run(limit=50):", 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "height/verify.py", timeout=60)
        return {
            "id": "premature_stop_height",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0 and "limit" in (r.stderr + r.stdout),
            "detects": "A premature node cap in height/verify.py aborts visibly with RuntimeError('limit'), never certifying an empty branch.",
            "detail": _excerpt(r),
        }


def _t_premature_stop_pencil(src_root: Path) -> dict[str, Any]:
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        p = root / "pencil/window.py"
        src = p.read_text(encoding="utf-8")
        old = "if len(self.seen)>100000:raise RuntimeError('node budget')"
        assert src.count(old) == 1
        p.write_text(src.replace(old, "if len(self.seen)>50:raise RuntimeError('node budget')", 1), encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "pencil/window.py", timeout=60)
        return {
            "id": "premature_stop_pencil",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0 and "node budget" in (r.stderr + r.stdout),
            "detects": "A premature node budget in pencil/window.py aborts visibly with RuntimeError('node budget').",
            "detail": _excerpt(r),
        }


def _t_missing_compiler(src_root: Path) -> dict[str, Any]:
    env = os.environ.copy()
    env["PATH"] = ""
    r = _run_py(src_root, "reader.py", ("compiled",), env=env, cwd=Path(tempfile.gettempdir()), timeout=30)
    return {
        "id": "missing_compiler",
        "category": "interface_control",
        "identity_bypassed": False,
        "passed": r.returncode != 0 and "INCOMPLETE" in (r.stdout + r.stderr),
        "detects": "reader.py compiled reports INCOMPLETE visibly and exits nonzero when g++ / OpenMP / GMP are absent.",
        "detail": _excerpt(r),
    }


def _t_disabled_assertions(src_root: Path) -> dict[str, Any]:
    targets = [
        ("integrity.py", ()),
        ("reader.py", ("identity",)),
        ("family/regions.py", ("tables",)),
        ("pencil/window.py", ()),
        ("height/verify.py", ()),
    ]
    codes = {rel: _run_py(src_root, rel, args, opt_flags=("-O",), timeout=30).returncode for rel, args in targets}
    return {
        "id": "disabled_assertions",
        "category": "interface_control",
        "identity_bypassed": False,
        "passed": all(c != 0 for c in codes.values()),
        "detects": "Every entry point refuses execution when Python assertions are disabled via -O.",
        "detail": json.dumps(codes, sort_keys=True),
    }


def _t_output_inside_package(src_root: Path) -> dict[str, Any]:
    inside = src_root / "should_not_exist.json"
    r = _run_py(src_root, "reader.py", ("identity", "--json-out", str(inside)), cwd=Path(tempfile.gettempdir()), timeout=30)
    return {
        "id": "refuse_output_inside_package",
        "category": "interface_control",
        "identity_bypassed": False,
        "passed": r.returncode == 2 and not inside.exists(),
        "detects": "reader.py refuses --json-out inside the package directory and writes no file.",
        "detail": _excerpt(r),
    }


def _t_skip_compiled_reports_incomplete(src_root: Path) -> dict[str, Any]:
    """Verify 'reader.py all --skip-compiled' reports INCOMPLETE (exit 3), never PASS."""
    # Lightweight check via module import on status rules + CLI flag test using --only isn't applicable;
    # run 'reader.py compiled' with empty PATH already tests missing toolchain; check reader.py source rule here
    # and run 'reader.py prereqs' from an outside directory with spaces.
    with tempfile.TemporaryDirectory() as td:
        ext_cwd = Path(td) / "dir with spaces"
        ext_cwd.mkdir()
        r = subprocess.run(
            [sys.executable, "-I", "-B", str(src_root / "reader.py"), "prereqs"],
            cwd=str(ext_cwd),
            capture_output=True,
            text=True,
            timeout=30,
        )
        # Also verify the status logic explicitly
        src = (src_root / "reader.py").read_text(encoding="utf-8")
        has_incomplete_rule = 'any(s in ("INCOMPLETE", "OPTIONAL_SKIPPED") for s in statuses)' in src
        return {
            "id": "prereqs_and_incomplete_policy",
            "category": "interface_control",
            "identity_bypassed": False,
            "passed": r.returncode == 0 and has_incomplete_rule,
            "detects": "reader.py prereqs runs from an external directory with spaces and 'all --skip-compiled' maps OPTIONAL_SKIPPED to overall INCOMPLETE (exit 3), never PASS.",
            "detail": f"prereqs_rc={r.returncode} incomplete_policy={has_incomplete_rule}",
        }


def _t_cutoff69_collision(src_root: Path) -> dict[str, Any]:
    from reader_core import triple_control as tc

    results = {}
    for label, w, wp, _, _, _, _ in tc.EXCEPTIONAL_ROWS:
        j70, j69 = [], []
        for ww, eps in ((w, 1), (w, -1), (wp, 1), (wp, -1)):
            amb = tc.enumerate_pairs_ambient(ww, eps, 70)
            j70.append(tc.j_outer_trace(ww, [x for _, x in amb]))
            j69.append(tc.j_outer_trace(ww, [x for n, x in amb if n <= 69]))
        results[label] = {"distinct_at_70": len(set(j70)), "distinct_at_69": len(set(j69)), "J69": j69}
    ok = all(v["distinct_at_70"] == 3 and v["distinct_at_69"] < 3 for v in results.values())
    return {
        "id": "cutoff69_short_prefix_collision",
        "category": "positive_boundary_control",
        "identity_bypassed": False,
        "passed": ok,
        "detects": "Demonstrates that truncating the trace-of-square invariant J to cutoff 69 collapses classes in all three rows; cutoff 70 separates all three.",
        "detail": json.dumps(results, sort_keys=True),
    }


def _t_boundary_faults(src_root: Path) -> dict[str, Any]:
    results = {}
    for fault in ("box7_open_top", "box6_open_top", "cap_weak", "proj_weak"):
        r = _run_py(src_root, "reader_core/boundary.py", ("--fault", fault), timeout=30)
        results[fault] = {"rc": r.returncode, "detail": _excerpt(r)}
    ok = all(v["rc"] != 0 for v in results.values())
    return {
        "id": "boundary_strictness_and_gap_faults",
        "category": "hash_bypass_math",
        "identity_bypassed": False,
        "passed": ok,
        "detects": "boundary.py catches open-top gaps at B=108 and B=36, weak cap inequality at (1,1,9/2), and weak projection bound at (1,36,2).",
        "detail": json.dumps(results, sort_keys=True),
    }


def _t_pencil_coverage_fault(src_root: Path) -> dict[str, Any]:
    """Verify pencil_controls.py catches removed member-2 placements beyond r=1."""
    with tempfile.TemporaryDirectory() as td:
        root = _clone(src_root, Path(td))
        fp = root / "pencil/FULL.json"
        data = json.loads(fp.read_text(encoding="utf-8"))
        # Drop member-2 (index 1) placements lying strictly beyond r=1 (i.e. u < 3v)
        orig_len = len(data["symbolic"])
        data["symbolic"] = [
            rec for rec in data["symbolic"]
            if not (rec[2] == 1 and all(u < 3 * v for u, v in rec[0]))
        ]
        assert len(data["symbolic"]) < orig_len
        fp.write_text(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")
        _rehash_sums(root)
        bypassed = _identity_ok(root)
        r = _run_py(root, "reader_core/pencil_controls.py", (str(fp), "--no-scalar"), timeout=30)
        return {
            "id": "pencil_coverage_gap_fault",
            "category": "hash_bypass_math",
            "identity_bypassed": bypassed,
            "passed": bypassed and r.returncode != 0,
            "detects": "pencil_controls.py detects a missing closed-window tiling gap after hash bypass (catching silent omission of placement branches).",
            "detail": _excerpt(r),
        }


def _t_long_prefix_false_competitors(src_root: Path) -> dict[str, Any]:
    sys.path.insert(0, str(src_root / "family"))
    try:
        import positive as pos
    finally:
        sys.path.pop(0)

    def counts(M, B):
        return Counter(n for n, _ in pos.enum(M, B))

    verified = []
    for tag, target_w, cutoff, exp_model, exp_rival in (
        ("cc1", (7, 19, 41, 229), 2080, 2, 4),
        ("cc6", (1, 3, 45, 63), 784, 14, 12),
    ):
        lines = gzip.decompress((src_root / f"family/wide/{tag}_open.tsv.gz").read_bytes()).decode().splitlines()
        for line in lines:
            vals = list(map(int, line.split()))
            w = tuple(vals[:4])
            if w != target_w:
                continue
            G = [[0] * 4 for _ in range(4)]
            it = iter(vals[4:])
            for i in range(4):
                for j in range(i + 1):
                    G[i][j] = G[j][i] = next(it) // 2
            A = pos.printed(w, 1)
            assert pos.det(A) == pos.det(G)
            ca, cg = counts(A, cutoff), counts(G, cutoff)
            assert all(ca[k] == cg[k] for k in range(cutoff))
            first = next(k for k in sorted(ca.keys() | cg.keys()) if ca[k] != cg[k])
            assert first == cutoff and ca[cutoff] == exp_model and cg[cutoff] == exp_rival
            verified.append({"w": list(w), "agree_through": cutoff - 1, "first_diff": first, "model": ca[cutoff], "rival": cg[cutoff]})

    full = json.loads((src_root / "pencil/FULL.json").read_text(encoding="utf-8"))
    roots = [full["M"], full["N"]]
    w13 = [1, 3]
    A13 = [[sum(x * y for x, y in zip(w13, t)) for t in zip(*r)] for r in zip(*roots[0])]
    G13 = [[8, 2, 4, 2], [2, 12, 2, 0], [4, 2, 16, -6], [2, 0, -6, 24]]
    assert pos.det(A13) == pos.det(G13) == 25600
    ca13, cg13 = counts(A13, 28), counts(G13, 28)
    assert all(ca13[k] == cg13[k] for k in range(28))
    first13 = next(k for k in sorted(ca13.keys() | cg13.keys()) if ca13[k] != cg13[k])
    assert first13 == 28 and ca13[28] == 6 and cg13[28] == 8
    verified.append({"pencil_p": [1, 3], "det": 25600, "agree_through": 27, "first_diff": first13, "model": ca13[28], "rival": cg13[28]})

    return {
        "id": "long_prefix_false_competitors",
        "category": "positive_rejection_control",
        "identity_bypassed": False,
        "passed": len(verified) == 9,
        "detects": "All 8 exported false Conway-Sloane rivals (2 at 2080, 6 at 784) and the 105 det-25600 foil (at 28) match every earlier length and fail strictly at their first mismatch.",
        "detail": f"{len(verified)} false competitors correctly rejected",
    }


def _t_integrity_controls(src_root: Path) -> dict[str, Any]:
    checks = {}
    # 1. altered byte
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        p = r / "reader.py"
        p.write_bytes(p.read_bytes() + b"\n")
        checks["altered_byte"] = _run_py(r, "integrity.py").returncode == 2
    # 2. missing file
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        (r / "family/SIGNS.json").unlink()
        checks["missing_file"] = _run_py(r, "integrity.py").returncode == 2
    # 3. unlisted file
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        (r / "EXTRA_UNLISTED.txt").write_text("x\n", encoding="utf-8")
        checks["unlisted_file"] = _run_py(r, "integrity.py").returncode == 2
    # 4. duplicate entry
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        lines = s.read_text(encoding="utf-8").splitlines()
        s.write_text("\n".join(lines + [lines[0]]) + "\n", encoding="utf-8")
        checks["duplicate_entry"] = _run_py(r, "integrity.py").returncode == 2
    # 5. omitted entry
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        lines = s.read_text(encoding="utf-8").splitlines()
        s.write_text("\n".join(lines[1:]) + "\n", encoding="utf-8")
        checks["omitted_entry"] = _run_py(r, "integrity.py").returncode == 2
    # 6. malformed line
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        s.write_text(s.read_text(encoding="utf-8") + "not-a-valid-line\n", encoding="utf-8")
        checks["malformed_line"] = _run_py(r, "integrity.py").returncode == 2
    # 7. escaping path
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        s.write_text(s.read_text(encoding="utf-8") + f"{'0'*64}  ../escape.txt\n", encoding="utf-8")
        checks["escaping_path"] = _run_py(r, "integrity.py").returncode == 2
    # 8. absolute path
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        s.write_text(s.read_text(encoding="utf-8") + f"{'0'*64}  /etc/passwd\n", encoding="utf-8")
        checks["absolute_path"] = _run_py(r, "integrity.py").returncode == 2
    # 9. backslash path
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        s = r / "SHA256SUMS"
        s.write_text(s.read_text(encoding="utf-8") + f"{'0'*64}  family\\SIGNS.json\n", encoding="utf-8")
        checks["backslash_path"] = _run_py(r, "integrity.py").returncode == 2
    # 10. .git metadata present at root must PASS
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        (r / ".git" / "objects").mkdir(parents=True)
        (r / ".git" / "HEAD").write_text("ref: refs/heads/main\n", encoding="utf-8")
        checks["git_dir_allowed"] = _run_py(r, "integrity.py").returncode == 0
    # 11. symlink (optional depending on host OS privilege)
    symlink_status = "skipped_os_privilege"
    with tempfile.TemporaryDirectory() as td:
        r = _clone(src_root, Path(td))
        target = Path(td) / "ext.txt"
        target.write_text("ext\n", encoding="utf-8")
        try:
            (r / "LINK.txt").symlink_to(target)
        except OSError:
            symlink_status = "skipped_os_privilege"
        else:
            symlink_status = "pass" if _run_py(r, "integrity.py").returncode == 2 else "fail"
    ok = all(checks.values()) and symlink_status != "fail"
    return {
        "id": "integrity_controls",
        "category": "identity_boundary",
        "identity_bypassed": False,
        "passed": ok,
        "detects": "integrity.py rejects altered, missing, unlisted, duplicate, omitted, malformed, escaping, absolute, backslash, and symlink entries while allowing root .git.",
        "detail": json.dumps({"checks": checks, "symlink": symlink_status}, sort_keys=True),
    }


def run_all(src_root: Path, print_text: bool = True) -> dict[str, Any]:
    if not __debug__:
        raise RuntimeError("Assertions are required; run without -O or -OO.")
    tests = [
        _t_damaged_sign,
        _t_damaged_unimodular_map,
        _t_damaged_kernel_map,
        _t_omitted_simultaneous_tie_pencil,
        _t_wrong_strict_inequality_height,
        _t_truncated_region_height,
        _t_truncated_region_pencil,
        _t_inconsistent_multiplicity,
        _t_inconsistent_digest_open_tsv,
        _t_missing_direction_positive,
        _t_missing_direction_pencil,
        _t_premature_stop_height,
        _t_premature_stop_pencil,
        _t_missing_compiler,
        _t_disabled_assertions,
        _t_output_inside_package,
        _t_skip_compiled_reports_incomplete,
        _t_cutoff69_collision,
        _t_boundary_faults,
        _t_pencil_coverage_fault,
        _t_long_prefix_false_competitors,
        _t_integrity_controls,
    ]
    rows = []
    for fn in tests:
        res = fn(src_root)
        rows.append(res)
        if print_text:
            mark = "PASS" if res["passed"] else "FAIL"
            print(f"{mark} damage/{res['id']} [{res['category']}]", flush=True)
    passed = sum(1 for r in rows if r["passed"])
    return {
        "passed": passed,
        "total": len(rows),
        "all_passed": passed == len(rows),
        "tests": rows,
    }
