"""Portable offline reader for the ordinary length-spectrum inverse (rank four).

Single documented entry point (Python 3.10+, standard library only for identity/example/quick/native/damage;
assertions required, never -O or -OO). Compiled stages require Linux, g++ with C++17 and OpenMP, and primary
compilation also requires GMP C++ development headers and libraries (gmpxx.h, -lgmpxx -lgmp).

Usage (from any working directory, including paths with spaces):
    python -I -B reader.py identity [--json-out FILE]
    python -I -B reader.py example  [--json-out FILE]
    python -I -B reader.py quick    [--json-out FILE]
    python -I -B reader.py native   [--json-out FILE]
    python -I -B reader.py compiled [--threads N] [--sanitize] [--only 1..7] [--json-out FILE]
    python -I -B reader.py other    [--threads N] [--only 1..7] [--json-out FILE]
    python -I -B reader.py damage   [--json-out FILE]
    python -I -B reader.py all      [--threads N] [--skip-compiled] [--json-out FILE]
    python -I -B reader.py prereqs

Exit codes:
    0  PASS
    1  FAIL (failed stage, disabled assertions, or uncaught fault)
    2  Bad usage, output path inside package, or failed standalone identity stage
    3  INCOMPLETE (required compiler/library unavailable, partial --only subset or --skip-compiled)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

if not __debug__:
    raise SystemExit("Assertions are required; run Python without -O or -OO.")
if sys.version_info < (3, 10):
    raise SystemExit(f"Python 3.10+ required; found {sys.version_info[0]}.{sys.version_info[1]}")

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))


def _check_outside_pkg(path_str: str, label: str) -> Path:
    p = Path(path_str).resolve()
    if p == HERE or HERE in p.parents:
        print(f"ERROR: {label} must lie outside the package directory.", file=sys.stderr)
        raise SystemExit(2)
    return p


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def _probe_compiler(need_gmp: bool, need_ubsan: bool = False) -> dict[str, Any]:
    """Probe C++17 + OpenMP (+ optional GMP C++ / UBSan) without modifying the system."""
    info: dict[str, Any] = {
        "gxx_found": False,
        "gxx_version": None,
        "openmp_ok": False,
        "gmp_ok": None if not need_gmp else False,
        "ubsan_ok": None if not need_ubsan else False,
        "missing": [],
    }
    gxx = shutil.which("g++")
    if not gxx:
        info["missing"].append("g++ (C++17 compiler)")
        return info
    info["gxx_found"] = True
    try:
        vr = subprocess.run([gxx, "--version"], capture_output=True, text=True, timeout=15)
        if vr.returncode == 0 and vr.stdout:
            info["gxx_version"] = vr.stdout.splitlines()[0].strip()
    except OSError as exc:
        info["missing"].append(f"g++ invocation failed: {exc}")
        return info

    with tempfile.TemporaryDirectory() as td:
        d = Path(td)
        omp_src = d / "omp_probe.cpp"
        omp_src.write_text(
            "#include <omp.h>\nint main(){int s=0;\n#pragma omp parallel for reduction(+:s)\n"
            "for(int i=0;i<4;i++)s+=i;return s==6?0:1;}\n",
            encoding="utf-8",
        )
        omp_exe = d / "omp_probe"
        r = subprocess.run(
            [gxx, "-O2", "-std=c++17", "-fopenmp", "-D_GLIBCXX_ASSERTIONS", str(omp_src), "-o", str(omp_exe)],
            capture_output=True,
            text=True,
            timeout=30,
        )
        if r.returncode == 0 and subprocess.run([str(omp_exe)], capture_output=True, timeout=15).returncode == 0:
            info["openmp_ok"] = True
        else:
            info["missing"].append("OpenMP / C++17 support in g++")

        if need_gmp:
            gmp_src = d / "gmp_probe.cpp"
            gmp_src.write_text(
                "#include <gmpxx.h>\nint main(){mpz_class a(12);return (a*a==144)?0:1;}\n",
                encoding="utf-8",
            )
            gmp_exe = d / "gmp_probe"
            r2 = subprocess.run(
                [gxx, "-O2", "-std=c++17", "-fopenmp", "-D_GLIBCXX_ASSERTIONS", str(gmp_src), "-lgmpxx", "-lgmp", "-o", str(gmp_exe)],
                capture_output=True,
                text=True,
                timeout=30,
            )
            if r2.returncode == 0 and subprocess.run([str(gmp_exe)], capture_output=True, timeout=15).returncode == 0:
                info["gmp_ok"] = True
            else:
                info["missing"].append("GMP C++ development headers/libraries (gmpxx.h, -lgmpxx, -lgmp)")

        if need_ubsan:
            ub_exe = d / "ub_probe"
            r3 = subprocess.run(
                [gxx, "-O2", "-std=c++17", "-fopenmp", "-fsanitize=undefined", "-fno-sanitize-recover=all", str(omp_src), "-o", str(ub_exe)],
                capture_output=True,
                text=True,
                timeout=30,
            )
            if r3.returncode == 0 and subprocess.run([str(ub_exe)], capture_output=True, timeout=15).returncode == 0:
                info["ubsan_ok"] = True
            else:
                info["missing"].append("Undefined-behaviour sanitizer runtime (-fsanitize=undefined)")

    return info


def _run_child(script_rel: str, args: tuple[str, ...] = ()) -> tuple[int, str]:
    """Run a child script with -I -B, capturing and re-emitting stdout/stderr so logs never lose output."""
    target = (HERE / script_rel).resolve()
    target.relative_to(HERE)
    cmd = [sys.executable, "-I", "-B", str(target), *args]
    print(f"Run {script_rel} {' '.join(args)}".rstrip(), flush=True)
    proc = subprocess.run(cmd, cwd=str(target.parent), capture_output=True, text=True)
    if proc.stdout:
        sys.stdout.write(proc.stdout)
        if not proc.stdout.endswith("\n"):
            sys.stdout.write("\n")
        sys.stdout.flush()
    if proc.stderr:
        sys.stderr.write(proc.stderr)
        if not proc.stderr.endswith("\n"):
            sys.stderr.write("\n")
        sys.stderr.flush()
    return proc.returncode, proc.stdout


def _inputs_digest(rel_paths: tuple[str, ...]) -> dict[str, str]:
    return {r: _sha256_file(HERE / r) for r in rel_paths if (HERE / r).is_file()}


def _stage_rec(
    stage: str,
    status: str,
    kind: str,
    claims: list[str],
    inputs: tuple[str, ...],
    compiler_info: dict[str, Any] | None = None,
    summary_metrics: dict[str, Any] | None = None,
    note: str = "",
) -> dict[str, Any]:
    return {
        "stage": stage,
        "status": status,
        "kind": kind,
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "assertions_enabled": __debug__,
        "compiler_info": compiler_info,
        "inputs_digest": _inputs_digest(inputs),
        "claims": claims,
        "summary_metrics": summary_metrics or {},
        "note": note,
    }


def _stage_identity() -> dict[str, Any]:
    rc, _ = _run_child("integrity.py")
    return _stage_rec(
        "identity",
        "PASS" if rc == 0 else "FAIL",
        "IDENTITY_ONLY",
        ["archive-integrity"],
        ("SHA256SUMS", "integrity.py"),
        note="File-digest identity check only; proves no theorem.",
    )


def _stage_example() -> dict[str, Any]:
    from reader_core import triple_control

    try:
        res = triple_control.run_example(print_text=True)
        return _stage_rec(
            "example",
            "PASS",
            "LIVE_EXACT",
            ["exceptional-triples", "scale-separation"],
            ("reader_core/triple_control.py",),
            summary_metrics={
                "distinct_spectra_up_to_scale": res["distinct_spectra_up_to_scale"],
                "common_minimum_div6": res["common_minimum_div6"],
                "determinants_div6": res["determinants_div6"],
            },
            note="Three exceptional rays checked via trace-of-square J, row maps, two-shell witnesses, and cutoff-69 warning.",
        )
    except Exception as exc:
        print(f"FAIL example: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        return _stage_rec(
            "example",
            "FAIL",
            "LIVE_EXACT",
            ["exceptional-triples", "scale-separation"],
            ("reader_core/triple_control.py",),
            note=f"{type(exc).__name__}: {exc}",
        )


def _stage_quick() -> dict[str, Any]:
    ex = _stage_example()
    if ex["status"] != "PASS":
        return _stage_rec("quick", "FAIL", "LIVE_EXACT", ["printed-tables"], (), note="example sub-stage failed")
    steps = [
        ("family/regions.py", ("tables",)),
        ("reader_core/boundary.py", ()),
        ("reader_core/pencil_controls.py", (str(HERE / "pencil" / "FULL.json"),)),
        ("pencil/map_check.py", ()),
        ("middlemix/attach.py", ()),
    ]
    for rel, args in steps:
        rc, _ = _run_child(rel, args)
        if rc != 0:
            return _stage_rec(
                "quick",
                "FAIL",
                "LIVE_EXACT",
                ["printed-tables"],
                (rel,),
                note=f"{rel} exited with code {rc}",
            )
    return _stage_rec(
        "quick",
        "PASS",
        "LIVE_EXACT",
        ["exceptional-triples", "graph-placements", "signed-parents", "pencil-spotlights", "middle-ratio-gluing"],
        (
            "reader_core/triple_control.py",
            "reader_core/boundary.py",
            "reader_core/pencil_controls.py",
            "family/POSITIVE.json",
            "family/WITNESSES.json",
            "family/PLACEMENTS.json",
            "family/PARENTS.json",
            "family/SIGNS.json",
            "family/REGIONS.json",
            "pencil/FULL.json",
            "middlemix/CENTRES_dual.json",
            "middlemix/CENTRES_top.json",
            "middlemix/CENTRES_pos.json",
            "middlemix/CENTRES_neg.json",
        ),
        note="Printed triples, 6,400-cell no-gap boundary check, 105 merger/nonmerger/outside/foil/coverage controls, placements, 6 parents, 624 sign exclusions, 105 map spotlight, and middle-ratio gluing.",
    )


def _stage_native() -> dict[str, Any]:
    qk = _stage_quick()
    if qk["status"] != "PASS":
        return _stage_rec("native", "FAIL", "REGENERATED_AND_WITNESS", ["native-regeneration"], (), note="quick sub-stage failed")
    steps = [
        ("pencil/window.py", ()),
        ("height/verify.py", ()),
        ("middlemix/resolve.py", ("dual", "top", "pos", "neg")),
    ]
    for rel, args in steps:
        rc, _ = _run_child(rel, args)
        if rc != 0:
            return _stage_rec(
                "native",
                "FAIL",
                "REGENERATED_AND_WITNESS",
                ["native-regeneration"],
                (rel,),
                note=f"{rel} exited with code {rc}",
            )
    return _stage_rec(
        "native",
        "PASS",
        "REGENERATED_AND_WITNESS",
        ["pencil-inverse", "height-one-lemma", "middle-ratio-centres"],
        ("pencil/window.py", "pencil/FULL.json", "height/verify.py", "height/CONE.json", "middlemix/resolve.py"),
        note="Full pure-Python regeneration of the 105 inverse (208 scalar restarts), 2,825-cone height proof, and 4 centre reductions.",
    )


def _stage_compiled(mode: str, threads: int, sanitize: bool = False, only: list[int] | None = None) -> dict[str, Any]:
    assert mode in ("primary", "second")
    stage = "compiled" if mode == "primary" else "other"
    need_gmp = mode == "primary"
    claim = "primary-seven-boxes" if mode == "primary" else "alternate-seven-boxes"
    comp = _probe_compiler(need_gmp=need_gmp, need_ubsan=sanitize)
    if comp["missing"]:
        msg = "Missing required toolchain: " + "; ".join(comp["missing"])
        print(f"INCOMPLETE {stage}: {msg}", file=sys.stderr, flush=True)
        return _stage_rec(stage, "INCOMPLETE", "REGENERATED_AND_WITNESS", [claim], ("family/regions.py",), compiler_info=comp, note=msg)

    args = [mode, "--threads", str(threads)]
    if sanitize:
        args.append("--sanitize")
    if only:
        args.extend(["--only", *map(str, only)])
    rc, _ = _run_child("family/regions.py", tuple(args))
    if rc != 0:
        return _stage_rec(
            stage,
            "FAIL",
            "REGENERATED_AND_WITNESS",
            [claim],
            ("family/regions.py", "family/REGIONS.json"),
            compiler_info=comp,
            note=f"family/regions.py exited with code {rc}",
        )
    if only and sorted(set(only)) != list(range(1, 8)):
        note = f"Partial subset run (--only {only}); not a full 7-box proof check."
        print(f"INCOMPLETE {stage}: {note}", flush=True)
        return _stage_rec(
            stage,
            "INCOMPLETE",
            "REGENERATED_AND_WITNESS",
            [claim],
            ("family/regions.py", "family/REGIONS.json"),
            compiler_info=comp,
            summary_metrics={"threads": threads, "sanitize": sanitize, "regions": sorted(set(only))},
            note=note,
        )
    return _stage_rec(
        stage,
        "PASS",
        "REGENERATED_AND_WITNESS",
        [claim],
        ("family/regions.py", "family/REGIONS.json"),
        compiler_info=comp,
        summary_metrics={"threads": threads, "sanitize": sanitize, "regions": list(range(1, 8))},
        note=(
            "All 7 primary boxes regenerated, raw exports and second scalar check verified."
            if mode == "primary"
            else "All 7 independent polygon-hull covers regenerated and scalar-checked (4,663,407 scalar entries)."
        ),
    )


def _stage_damage() -> dict[str, Any]:
    from reader_core import damage_tests

    res = damage_tests.run_all(HERE, print_text=True)
    return _stage_rec(
        "damage",
        "PASS" if res["all_passed"] else "FAIL",
        "ADVERSE_TEST",
        ["fault-rejection", "long-prefix-false-rivals"],
        ("reader_core/damage_tests.py",),
        summary_metrics={"passed": res["passed"], "total": res["total"], "tests": res["tests"]},
        note="Mathematical fault rejection after hash bypass, interface guards, cutoff-69 collision, and long-prefix false competitors.",
    )


def _write_receipt(out_str: str, payload: dict[str, Any]) -> None:
    p = _check_outside_pkg(out_str, "--json-out")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")


def _status_to_exit(statuses: list[str]) -> int:
    if any(s == "FAIL" for s in statuses):
        return 1
    if any(s in ("INCOMPLETE", "OPTIONAL_SKIPPED") for s in statuses):
        return 3
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Portable reader for the rank-four ordinary inverse.")
    ap.add_argument("stage", choices=("identity", "example", "quick", "native", "compiled", "other", "damage", "all", "prereqs"))
    ap.add_argument("--threads", type=int, default=1, choices=range(1, 17), metavar="N")
    ap.add_argument("--sanitize", action="store_true", help="Enable UBSan on primary compiled stage.")
    ap.add_argument("--only", type=int, nargs="+", choices=range(1, 8), help="Run only listed region indices (marks stage INCOMPLETE).")
    ap.add_argument("--skip-compiled", action="store_true", help="For 'all' only: explicitly mark compiled/other as OPTIONAL_SKIPPED.")
    ap.add_argument("--json-out", help="Write deterministic public JSON receipt outside package directory.")
    args = ap.parse_args(argv)

    if args.json_out:
        _check_outside_pkg(args.json_out, "--json-out")
    if args.sanitize and args.stage != "compiled":
        ap.error("--sanitize applies only to stage 'compiled'")
    if args.only and args.stage not in ("compiled", "other"):
        ap.error("--only applies only to stages 'compiled' and 'other'")
    if args.skip_compiled and args.stage != "all":
        ap.error("--skip-compiled applies only to stage 'all'")

    if args.stage == "prereqs":
        info = {
            "python_version": platform.python_version(),
            "platform": platform.system(),
            "assertions_enabled": __debug__,
            "native_python_stages": "supported (standard library only, no compiler)",
            "compiled_primary": _probe_compiler(need_gmp=True, need_ubsan=True),
            "compiled_other": _probe_compiler(need_gmp=False, need_ubsan=False),
        }
        print(json.dumps(info, indent=2, sort_keys=True))
        if args.json_out:
            _write_receipt(args.json_out, info)
        return 0

    stages: list[dict[str, Any]] = []
    if args.stage == "identity":
        stages.append(_stage_identity())
    else:
        ident = _stage_identity()
        stages.append(ident)
        if ident["status"] == "PASS":
            if args.stage == "example":
                stages.append(_stage_example())
            elif args.stage == "quick":
                stages.append(_stage_quick())
            elif args.stage == "native":
                stages.append(_stage_native())
            elif args.stage == "compiled":
                stages.append(_stage_compiled("primary", args.threads, sanitize=args.sanitize, only=args.only))
            elif args.stage == "other":
                stages.append(_stage_compiled("second", args.threads, only=args.only))
            elif args.stage == "damage":
                stages.append(_stage_damage())
            elif args.stage == "all":
                stages.append(_stage_native())
                if args.skip_compiled:
                    stages.append(_stage_rec("compiled", "OPTIONAL_SKIPPED", "REGENERATED_AND_WITNESS", ["primary-seven-boxes"], (), note="Skipped explicitly via --skip-compiled; full proof check is INCOMPLETE."))
                    stages.append(_stage_rec("other", "OPTIONAL_SKIPPED", "REGENERATED_AND_WITNESS", ["alternate-seven-boxes"], (), note="Skipped explicitly via --skip-compiled; full proof check is INCOMPLETE."))
                else:
                    stages.append(_stage_compiled("primary", args.threads))
                    stages.append(_stage_compiled("second", args.threads))
                stages.append(_stage_damage())
            # Re-check integrity at end to confirm nothing wrote inside package
            if args.stage in ("example", "quick", "native", "compiled", "other", "damage", "all"):
                stages.append(_stage_identity() | {"stage": "identity_after"})

    statuses = [s["status"] for s in stages]
    overall = (
        "FAIL"
        if "FAIL" in statuses
        else "INCOMPLETE"
        if any(s in ("INCOMPLETE", "OPTIONAL_SKIPPED") for s in statuses)
        else "PASS"
    )
    receipt = {
        "schema": "rank4-ordinary-inverse-reader-v1",
        "overall_status": overall,
        "platform": platform.system(),
        "python_version": platform.python_version(),
        "assertions_enabled": __debug__,
        "timing_policy": "mutable timestamps and host-specific absolute paths omitted from receipt",
        "stages": stages,
    }
    if args.json_out:
        _write_receipt(args.json_out, receipt)
    print(f"RESULT {args.stage}: {overall}", flush=True)
    if args.stage == "identity" and overall != "PASS":
        return 2
    return _status_to_exit(statuses)


if __name__ == "__main__":
    raise SystemExit(main())
