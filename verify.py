#!/usr/bin/env python3
"""Verify mutual-information probe outputs and compare them with the release data."""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SIZES = ("8", "10", "12", "14", "16")
MODELS = ("0.5", "1.0", "1.5", "2.0", "3.0", "XX")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def number(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def load(path):
    def reject(value):
        raise ValueError(f"Non-finite JSON constant {value} in {path}")
    with open(path) as f:
        return json.load(f, parse_constant=reject)


def verify(r):
    p = r["parameters"]
    require(p["gamma"] == 0 and p["L_main"] == 14, "Unexpected parameters: expected gamma=0 and L=14")
    require(p["L_check"] == [8, 10, 12, 14, 16], "Unexpected finite-size sweep")
    require(set(r["main"]) == set(MODELS), "Missing or unexpected main models")
    require(set(r["finite_size"]) == set(SIZES), "Missing or unexpected lattice sizes")

    total = 0
    violations = 0
    ratios = []
    for L in SIZES:
        group = r["finite_size"][L]
        require(set(group) == set(MODELS), f"Missing or unexpected models at L={L}")
        for model, entry in group.items():
            s = entry["wvhc_summary"]
            n = s["number_checked"]
            require(isinstance(n, int) and n > 0, f"Invalid WVHC count at L={L}, {model}")
            require(s["violations"] == 0, f"WVHC violation at L={L}, {model}")
            q = s["minimum_ratio"]
            require(number(q) and q >= 1, f"WVHC ratio below 1 at L={L}, {model}: {q}")
            total += n
            violations += s["violations"]
            ratios.append(q)

    v = r["verification"]
    require(total == v["total_wvhc_checks"] == 1971, f"Expected 1971 WVHC checks, found {total} in detailed summaries and {v['total_wvhc_checks']} in verification")
    require(violations == v["total_wvhc_violations"] == 0, "WVHC violations recorded")
    require(number(v["minimum_wvhc_ratio"]) and v["minimum_wvhc_ratio"] == min(ratios),
            "Inconsistent minimum WVHC ratio")

    # Independently recompute every detailed L=14 bound from the stored correlators.
    for model in MODELS:
        m = r["main"][model]
        require(m["gamma"] == 0 and m["L"] == 14, f"Unexpected main state for {model}")
        count = 0
        local_ratios = []
        for row in m["spatial"]:
            groups = [
                (row["I"], list(row["wvhc"].values())),
                (row["local_algebra"].get("I"), list(row["local_wvhc"].values())),
                (row["classical_plaquette"]["I"], [row["classical_plaquette"]["wvhc"]]),
            ]
            for I, bounds in groups:
                for b in bounds:
                    C = b["C"]
                    require(number(C), f"Non-finite correlator for {model}")
                    if b["ratio"] is None:
                        require(abs(C) < 1e-14, f"Missing WVHC ratio for {model}")
                        continue
                    rhs = abs(C) ** 2 / 2.0
                    require(number(I) and rhs > 0, f"Invalid WVHC data for {model}")
                    require(math.isclose(b["rhs"], rhs, rel_tol=1e-10, abs_tol=1e-28),
                            f"Inconsistent WVHC right-hand side for {model}")
                    require(I >= rhs, f"WVHC violation for {model}, d={row['d']}")
                    require(math.isclose(b["ratio"], I / rhs, rel_tol=1e-10, abs_tol=1e-12),
                            f"Inconsistent WVHC ratio for {model}")
                    count += 1
                    local_ratios.append(I / rhs)
        s = r["finite_size"]["14"][model]["wvhc_summary"]
        require(count == s["number_checked"] == m["wvhc_summary"]["number_checked"],
                f"Detailed WVHC count mismatch for {model}")
        require(math.isclose(min(local_ratios), s["minimum_ratio"], rel_tol=1e-10),
                f"Detailed WVHC minimum mismatch for {model}")

    c = r["crosscheck"]
    require(c["L"] == 4, "Expected L=4 link-lattice cross-check")
    require(set(c["sectors"]) == {"1", "-1"}, "Missing cross-check parity sector")
    couplings = set(MODELS) - {"XX"}
    for sector in c["sectors"].values():
        require(set(sector["couplings"]) == couplings, "Missing cross-check coupling")
        for entry in sector["couplings"].values():
            a, b = entry["link_energies"], entry["dual_energies"]
            require(len(a) == len(b) and len(a) > 0, "Cross-check spectra have different lengths")
            diff = max(abs(x - y) for x, y in zip(sorted(a), sorted(b)))
            require(number(diff) and diff < 1e-12, f"Link/dual spectrum mismatch: {diff}")
    require(set(c["full_kogut_susskind"]) == {"K=+1", "K=-1"}, "Missing Kogut-Susskind sector")
    require(set(c["state_comparison"]) == couplings, "Missing density-matrix comparison")

    residuals = []

    def walk(x, path="crosscheck"):
        if isinstance(x, dict):
            for k, value in x.items():
                here = f"{path}.{k}"
                if k.endswith("residual") or k == "max_eigenvalue_difference":
                    if value is None:
                        require(k in ("local_I_residual", "residual"), f"Missing residual {here}")
                    else:
                        require(number(value) and 0 <= value < 1e-12, f"Cross-check failed: {here}={value}")
                        residuals.append(value)
                walk(value, here)
        elif isinstance(x, list):
            for i, value in enumerate(x):
                walk(value, f"{path}[{i}]")

    walk(c)
    require(len(residuals) == 102, f"Expected 102 cross-check residuals, found {len(residuals)}")

    a = r["analytic_spectrum_verification"]["max_difference"]
    require(number(a) and 0 <= a < 1e-8, f"Analytic spectrum mismatch: {a}")
    for k in ("max_correlator_difference", "max_effective_gap_difference"):
        e = r["euclidean_verification"][k]
        require(number(e) and 0 <= e < 1e-10, f"Euclidean verification failed: {k}={e}")

    print(f"PASS: WVHC {total}/1971 checks; minimum ratio {min(ratios):.6f}")
    print(f"PASS: link/dual cross-check; max eigenvalue difference {c['max_eigenvalue_difference']:.6e}; "
          f"max of all {len(residuals)} residuals {max(residuals):.6e} (< 1e-12)")


def compare(new, ref):
    stats = {"numeric": 0, "different": 0, "max_abs": 0.0, "max_path": ""}
    errors = []

    def walk(a, b, path):
        if path == "runtime_seconds":
            return
        if isinstance(b, dict):
            if not isinstance(a, dict) or set(a) != set(b):
                errors.append(f"{path}: dictionary keys differ")
                return
            for k in b:
                walk(a[k], b[k], f"{path}.{k}" if path else k)
        elif isinstance(b, list):
            if not isinstance(a, list) or len(a) != len(b):
                errors.append(f"{path}: list lengths or types differ")
                return
            for i, (x, y) in enumerate(zip(a, b)):
                walk(x, y, f"{path}[{i}]")
        elif isinstance(b, (int, float)) and not isinstance(b, bool):
            stats["numeric"] += 1
            if not number(a) or not number(b):
                errors.append(f"{path}: non-numeric or non-finite value")
                return
            d = abs(a - b)
            if d:
                stats["different"] += 1
                if d > stats["max_abs"]:
                    stats["max_abs"] = d
                    stats["max_path"] = path
            if d > 1e-12 + 1e-10 * abs(b):
                errors.append(f"{path}: {a!r} != reference {b!r}")
        elif a != b or type(a) is not type(b):
            errors.append(f"{path}: {a!r} != reference {b!r}")

    walk(new, ref, "")
    if errors:
        raise ValueError(f"{len(errors)} differences from reference:\n" + "\n".join(errors[:20]))
    print(f"PASS: reference comparison; {stats['numeric']} numeric values, "
          f"{stats['different']} bitwise-different values, max absolute difference {stats['max_abs']:.6e}"
          + (f" at {stats['max_path']}" if stats["different"] else "")
          + " (runtime_seconds excluded)")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    ap.add_argument("--reference", type=Path, default=HERE / "reference_results.json")
    args = ap.parse_args()
    try:
        r = load(args.directory / "results.json")
        verify(r)
        compare(r, load(args.reference))
        from PIL import Image
        plot = args.directory / "mi_vs_gap.png"
        with Image.open(plot) as im:
            require(im.format == "PNG", "mi_vs_gap.png is not a PNG image")
            im.verify()
        with Image.open(plot) as im:
            im.load()
            print(f"PASS: mi_vs_gap.png is a valid {im.width}x{im.height} PNG")
    except Exception as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
