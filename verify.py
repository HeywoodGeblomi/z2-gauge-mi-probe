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
ATOL = 1e-9
RTOL = 1e-7
NOISE = 1e-12

# probe.py records a WVHC ratio when |C| >= 1e-12. This separates roundoff
# (around 1e-14) from resolved correlations. The inequality is still checked
# for every omitted correlator.
EXPECTED_COUNTS = {
    "8":  {"0.5": 43, "1.0": 43, "1.5": 43, "2.0": 43, "3.0": 43, "XX": 31},
    "10": {"0.5": 56, "1.0": 56, "1.5": 56, "2.0": 56, "3.0": 56, "XX": 40},
    "12": {"0.5": 69, "1.0": 69, "1.5": 69, "2.0": 69, "3.0": 69, "XX": 49},
    "14": {"0.5": 82, "1.0": 82, "1.5": 82, "2.0": 82, "3.0": 82, "XX": 58},
    "16": {"0.5": 95, "1.0": 95, "1.5": 95, "2.0": 95, "3.0": 95, "XX": 67},
}


def close(a, b, atol=ATOL, rtol=RTOL):
    return number(a) and number(b) and abs(a - b) <= atol + rtol * abs(b)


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
            expected = EXPECTED_COUNTS[L][model]
            require(not isinstance(n, bool) and n == expected,
                    f"Unexpected WVHC count at L={L}, {model}: {n}; expected {expected}")
            q = s["minimum_ratio"]
            require(number(q) and q >= 1, f"WVHC ratio below 1 at L={L}, {model}: {q}")
            for k in ("minimum_dual_ratio", "minimum_primary_ratio"):
                require(number(s[k]) and s[k] >= 1, f"WVHC {k} below 1 at L={L}, {model}")
            total += n
            violations += s["violations"]
            ratios.append(q)

    v = r["verification"]
    require(total == v["total_wvhc_checks"] == 1970,
            f"Expected 1970 WVHC checks, found {total} in detailed summaries and {v['total_wvhc_checks']} in verification")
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
                        require(abs(C) < NOISE, f"Missing WVHC ratio for {model}")
                        require(b["status"] != "checked", f"Inconsistent WVHC status for {model}")
                        require(number(I) and I >= abs(C) ** 2 / 2.0,
                                f"WVHC violation for omitted correlator, {model}, d={row['d']}")
                        require(b["rhs"] == abs(C) ** 2 / 2.0 or
                                math.isclose(b["rhs"], abs(C) ** 2 / 2.0, rel_tol=1e-10, abs_tol=0),
                                f"Inconsistent omitted WVHC right-hand side for {model}")
                        continue
                    require(b["status"] == "checked", f"Inconsistent WVHC status for {model}")
                    rhs = abs(C) ** 2 / 2.0
                    require(number(I) and rhs > 0, f"Invalid WVHC data for {model}")
                    require(math.isclose(b["rhs"], rhs, rel_tol=1e-10, abs_tol=1e-28),
                            f"Inconsistent WVHC right-hand side for {model}")
                    require(I >= rhs, f"WVHC violation for {model}, d={row['d']}")
                    require(math.isclose(b["ratio"], I / rhs, rel_tol=1e-10, abs_tol=1e-12),
                            f"Inconsistent WVHC ratio for {model}")
                    count += 1
                    local_ratios.append(I / rhs)
        if "symmetry_broken_superposition" in m:
            for row in m["symmetry_broken_superposition"]["spatial"]:
                b = row["wvhc"]
                C = b["C"]
                require(number(C) and number(row["I"]), f"Invalid superposition correlator for {model}")
                rhs = abs(C) ** 2 / 2.0
                require(row["I"] >= rhs, f"WVHC violation in superposition for {model}")
                require(math.isclose(b["rhs"], rhs, rel_tol=1e-10, abs_tol=0),
                        f"Inconsistent superposition right-hand side for {model}")
                if abs(C) >= NOISE:
                    require(number(b["ratio"]) and b["ratio"] >= 1 and
                            math.isclose(b["ratio"], row["I"] / rhs, rel_tol=1e-10),
                            f"Invalid superposition WVHC ratio for {model}")
                else:
                    require(b["ratio"] is None, f"Unexpected superposition WVHC ratio for {model}")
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
    for model, state in c["state_comparison"].items():
        require(state["rows"], f"Missing density-matrix rows for {model}")
        for row in state["rows"]:
            d = row["density_matrix_residual"]
            require(number(d) and 0 <= d < 1e-12, f"Density-matrix mismatch for {model}: {d}")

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

    for model in MODELS:
        m = r["main"][model]
        g = m["ground_residual"]
        require(number(g) and 0 <= g < 1e-10, f"Ground-state residual failed for {model}: {g}")
        verify_derived(m, f"main.{model}")
    for check in r["analytic_spectrum_verification"]["checks"]:
        d = check["max_difference"]
        require(number(d) and 0 <= d < 1e-8, "Analytic spectrum entry failed")
    d = v["max_relative_entropy_difference"]
    require(number(d) and 0 <= d < 1e-10, "Mutual information disagrees with relative entropy")

    verify_xx(r)
    verify_euclidean(r)
    print(f"PASS: WVHC {total}/{total} recorded checks, zero violations; minimum ratio {min(ratios):.6f}")
    print(f"PASS: link/dual cross-check; max eigenvalue difference {c['max_eigenvalue_difference']:.6e}; "
          f"max of all {len(residuals)} residuals {max(residuals):.6e} (< 1e-12)")


def linear_fit(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((t - mx) ** 2 for t in x)
    slope = sum((t - mx) * (u - my) for t, u in zip(x, y)) / sxx
    intercept = my - slope * mx
    ss = sum((u - my) ** 2 for u in y)
    err = sum((u - (slope * t + intercept)) ** 2 for t, u in zip(x, y))
    return slope, (1 - err / ss if ss > 0 else 1.0), math.sqrt(err / n)


def fit_inputs(e, name, fit):
    rows = {row["d"]: row for row in e["spatial"]}
    getters = {
        "I": lambda q: q["I"],
        "C_primary": lambda q: q["correlators"][e["fits"]["primary_correlator"]],
        "C_ZZ": lambda q: q["correlators"]["ZZ"],
        "C_XX": lambda q: q["correlators"]["XX"],
        "C_YY": lambda q: q["correlators"]["YY"],
        "C_BB": lambda q: q["C_BB"],
        "C_EE": lambda q: q["C_EE"],
        "I_strict_local": lambda q: q["local_algebra"].get("I"),
        "I_classical": lambda q: q["classical_plaquette"]["I"],
        "I_two_site": lambda q: q.get("two_site", {}).get("I"),
        "fit_I": lambda q: q["I"],
        "fit_C": lambda q: q["C_ZZ"],
    }
    ds = fit["distances"]
    return ds, [getters[name](rows[d]) for d in ds]


def named_fits(m, prefix):
    for name, fit in m["fits"].items():
        if isinstance(fit, dict):
            yield m, name, fit, f"{prefix}.fits.{name}"
    if "symmetry_broken_superposition" in m:
        s = m["symmetry_broken_superposition"]
        for name in ("fit_I", "fit_C"):
            yield s, name, s[name], f"{prefix}.symmetry_broken_superposition.{name}"


def slope_inputs(r0, r1, key):
    if key == "m_MI_local_slope":
        return r0["I"], r1["I"], 0.5
    if key == "m_MI_strict_local_slope":
        return r0["local_algebra"]["I"], r1["local_algebra"]["I"], 0.5
    label = key[len("m_C_"):-len("_local_slope")]
    if label in ("X", "Y", "Z"):
        return r0["correlators"][label * 2], r1["correlators"][label * 2], 1.0
    if label in ("BB", "EE"):
        return r0["C_" + label], r1["C_" + label], 1.0
    raise ValueError(f"Unknown slope {key}")


def row_bounds(row):
    if "local_algebra" not in row:
        return [("wvhc", row["I"], row["wvhc"])]
    out = []
    for group, I in (("wvhc", row["I"]), ("local_wvhc", row["local_algebra"].get("I"))):
        for name, b in row[group].items():
            out.append((f"{group}.{name}", I, b))
    out.append(("classical_plaquette.wvhc", row["classical_plaquette"]["I"],
                row["classical_plaquette"]["wvhc"]))
    return out


def verify_fit(fit, ds, ys, L, path):
    require(fit is not None, f"Missing fit {path}")
    require(len(ds) >= 2 and all(number(y) and y != 0 for y in ys), f"Invalid fit inputs {path}")
    logs = [math.log(abs(y)) for y in ys]
    chord = [L / math.pi * math.sin(math.pi * d / L) for d in ds]
    for xs, exponent, rmse, r2 in (
        (ds, "exponential_rate", "exponential_log_rmse", "exponential_r_squared"),
        ([math.log(d) for d in ds], "power_exponent", "power_log_rmse", None),
        ([math.log(d) for d in chord], "chord_power_exponent", "chord_power_log_rmse", None),
    ):
        slope, rsq, err = linear_fit(xs, logs)
        expected = [(exponent, -slope), (rmse, err)]
        if r2:
            expected.append((r2, rsq))
        for k, value in expected:
            require(close(fit[k], value, 1e-8, 1e-9), f"Inconsistent fit {path}.{k}")
    p = fit["periodic_exponential"]
    require(isinstance(p, dict), f"Missing periodic fit {path}")
    rate, amp = p["rate"], p["amplitude"]
    require(number(rate) and number(amp) and amp > 0, f"Invalid periodic fit {path}")
    residual = [
        y - (math.log(amp) + logadd(-rate * d, -rate * (L - d)))
        for d, y in zip(ds, logs)
    ]
    err = math.sqrt(sum(x * x for x in residual) / len(residual))
    require(close(p["log_rmse"], err, 1e-8, 1e-9), f"Inconsistent periodic fit {path}")


def logadd(a, b):
    hi, lo = max(a, b), min(a, b)
    return hi + math.log1p(math.exp(lo - hi))


def verify_derived(m, prefix):
    L = m["L"]
    for e, name, fit, path in named_fits(m, prefix):
        ds, ys = fit_inputs(e, name, fit)
        verify_fit(fit, ds, ys, L, path)
    f = m["fits"]
    for k, value in (
        ("m_MI", f["I"]["exponential_rate"] / 2),
        ("m_C", f["C_primary"]["exponential_rate"]),
        ("m_MI_strict_local", f["I_strict_local"]["exponential_rate"] / 2),
        ("m_MI_periodic", f["I"]["periodic_exponential"]["rate"] / 2),
    ):
        require(close(f[k], value, 1e-12, 1e-12), f"Inconsistent decay rate {prefix}.fits.{k}")
    rows = m["spatial"]
    for i in range(len(rows) - 1):
        for k, value in rows[i].items():
            if k.endswith("_local_slope"):
                a, b, factor = slope_inputs(rows[i], rows[i + 1], k)
                if a == 0 or b == 0:
                    require(value is None, f"Unexpected slope {prefix}.spatial[{i}].{k}")
                else:
                    expected = -factor * math.log(abs(b / a))
                    require(close(value, expected, 1e-10, 1e-10),
                            f"Inconsistent slope {prefix}.spatial[{i}].{k}")


def xx_analytic(L):
    """Lowest two energies of the periodic XX ring from Jordan-Wigner fermions."""
    energies = []
    for N in range(L + 1):
        # Even fermion number: antiperiodic; odd fermion number: periodic.
        shift = 1 if N % 2 == 0 else 0
        eps = sorted(-4.0 * math.cos((2 * n + shift) * math.pi / L) for n in range(L))
        ground = sum(eps[:N])
        energies.append(ground)
        if 0 < N < L:
            energies.append(ground + eps[N] - eps[N - 1])
    return sorted(energies)[:2]


def multiplets(spectrum):
    groups = []
    for i, state in enumerate(spectrum):
        if groups and abs(state["energy"] - spectrum[groups[-1][0]]["energy"]) < 1e-7:
            groups[-1].append(i)
        else:
            groups.append([i])
    return groups


def multiplet_weights(spectrum, group):
    weights = {}
    for i in group:
        for k, w in spectrum[i]["magnetization_weights"].items():
            weights[k] = weights.get(k, 0.0) + w
    return weights


def verify_xx(r):
    # For every even L used here, half filling is a closed Fermi sea.
    # The Jordan-Wigner boundary condition depends on the fermion number,
    # including when L is a multiple of four. Excited levels can be degenerate.
    for L in SIZES:
        e0, e1 = xx_analytic(int(L))
        gap = r["finite_size"][L]["XX"]["Delta0"]
        require(e1 - e0 > 0.1 and close(gap, e1 - e0),
                f"XX ground state is not the expected unique state at L={L}")
    m = r["main"]["XX"]
    spectrum = m["low_spectrum"]
    require(len(spectrum) == 5, "Unexpected XX spectrum length")
    e0, e1 = xx_analytic(14)
    require(close(m["E0"], e0) and close(spectrum[0]["energy"], e0), "XX ground energy mismatch")
    require(multiplets(spectrum) == [[0], [1, 2], [3, 4]], "Unexpected XX multiplet structure")
    for i, state in enumerate(spectrum):
        weights = state["magnetization_weights"]
        require(all(number(w) and -1e-12 <= w <= 1 + 1e-9 for w in weights.values()),
                f"Invalid XX magnetization weights at level {i}")
        require(abs(sum(weights.values()) - 1) < 1e-6, f"XX weights not normalized at level {i}")
        mag = sum(float(k) * w for k, w in weights.items())
        require(close(state["magnetization"], mag, 1e-6, 1e-9),
                f"Inconsistent XX magnetization at level {i}")
        require(close(state["excitation"], state["energy"] - m["E0"]),
                f"Inconsistent XX excitation at level {i}")
    ground = spectrum[0]
    require(abs(ground["magnetization"]) < 1e-9 and
            set(ground["magnetization_weights"]) == {"0"} and
            close(ground["magnetization_weights"]["0"], 1),
            "XX ground state must have zero magnetization")
    print("PASS: XX ground states unique at L=8, 10, 12, 14, 16; degenerate excited multiplets checked")


def verify_euclidean(r):
    for model in ("1.0", "1.5", "2.0", "3.0", "XX"):
        m = r["main"][model]
        channel = "X_0" if model == "XX" else "sum_Z"
        last = m["euclidean"][channel][-1]
        require(close(last["effective_gap"], m["Delta0"], 1e-7, 1e-6),
                f"Euclidean-time gap does not recover Delta0 for {model}")


def residual_limit(path):
    k = path.split(".")[-1]
    if path.startswith("crosscheck.") and (k.endswith("residual") or k == "max_eigenvalue_difference"):
        return 1e-12
    if path.startswith("analytic_spectrum_verification.") and k == "max_difference":
        return 1e-8
    if path in ("euclidean_verification.max_correlator_difference",
                "euclidean_verification.max_effective_gap_difference",
                "verification.max_relative_entropy_difference"):
        return 1e-10
    if k == "ground_residual":
        return 1e-10
    return None


def compare(new, ref):
    stats = {"numeric": 0, "different": 0, "max_abs": 0.0, "max_path": "", "special": 0}
    errors = []
    # Paths whose derived values are checked separately or receive a tolerance
    # propagated from the underlying, independently compared quantities.
    propagated = {}
    skipped = set()

    def propagate(path, a, b):
        if number(a) and number(b):
            propagated[path] = abs(a - b)

    def noise_fit(e, name, fit):
        _, ys = fit_inputs(e, name, fit)
        return any(abs(y) < NOISE for y in ys)

    def mark_fit_noise(fit, path):
        for k, v in fit.items():
            here = f"{path}.{k}"
            if isinstance(v, dict):
                mark_fit_noise(v, here)
            elif isinstance(v, float):
                skipped.add(here)

    for model in MODELS:
        m, q = new["main"][model], ref["main"][model]
        pairs = [(m, q, f"main.{model}")]
        if "symmetry_broken_superposition" in m and "symmetry_broken_superposition" in q:
            pairs.append((m["symmetry_broken_superposition"], q["symmetry_broken_superposition"],
                          f"main.{model}.symmetry_broken_superposition"))
        for a, b, prefix in pairs:
            for i, (ra, rb) in enumerate(zip(a["spatial"], b["spatial"])):
                ba = {k: (I, bound) for k, I, bound in row_bounds(ra)}
                bb = {k: (I, bound) for k, I, bound in row_bounds(rb)}
                for k in ba.keys() & bb.keys():
                    Ia, x = ba[k]
                    Ib, y = bb[k]
                    path = f"{prefix}.spatial[{i}].{k}"
                    if abs(x["C"]) < NOISE and abs(y["C"]) < NOISE:
                        # Both correlators are at roundoff level. Their values and
                        # the inequalities themselves are still checked.
                        skipped.update((path + ".ratio", path + ".status"))
                    elif x["ratio"] is not None and y["ratio"] is not None:
                        propagate(path + ".ratio",
                                  Ia / (abs(x["C"]) ** 2 / 2),
                                  Ib / (abs(y["C"]) ** 2 / 2))
                if "local_algebra" in ra and i + 1 < len(a["spatial"]) and i + 1 < len(b["spatial"]):
                    for k in ra:
                        if k.endswith("_local_slope") and k in rb:
                            path = f"{prefix}.spatial[{i}].{k}"
                            a0, a1, factor = slope_inputs(ra, a["spatial"][i + 1], k)
                            b0, b1, factor = slope_inputs(rb, b["spatial"][i + 1], k)
                            if min(abs(a0), abs(a1), abs(b0), abs(b1)) < NOISE:
                                skipped.add(path)
                            else:
                                propagate(path, -factor * math.log(abs(a1 / a0)),
                                          -factor * math.log(abs(b1 / b0)))

        for e, name, fit, path in named_fits(m, f"main.{model}"):
            other = q
            if ".symmetry_broken_superposition." in path:
                other = q["symmetry_broken_superposition"]
                efit = other[name]
            else:
                efit = other["fits"][name]
            if noise_fit(e, name, fit) and noise_fit(other, name, efit):
                # The stored fit was independently recomputed from its own data.
                # Require the other run to contain only roundoff at the same points.
                da, ya = fit_inputs(e, name, fit)
                db, yb = fit_inputs(other, name, efit)
                require(da == db, f"Fit distances differ at {path}")
                if all(abs(x - y) <= NOISE for x, y in zip(ya, yb)):
                    mark_fit_noise(fit, path)
                    continue
            # Propagate the observed logarithmic differences through linear fits.
            ds, ya = fit_inputs(e, name, fit)
            db, yb = fit_inputs(other, name, efit)
            if ds != db or any(y == 0 for y in ya + yb):
                continue
            L = m["L"]
            la = [math.log(abs(y)) for y in ya]
            lb = [math.log(abs(y)) for y in yb]
            chord = [L / math.pi * math.sin(math.pi * d / L) for d in ds]
            for xs, exponent, rmse, r2 in (
                (ds, "exponential_rate", "exponential_log_rmse", "exponential_r_squared"),
                ([math.log(d) for d in ds], "power_exponent", "power_log_rmse", None),
                ([math.log(d) for d in chord], "chord_power_exponent", "chord_power_log_rmse", None),
            ):
                fa, fb = linear_fit(xs, la), linear_fit(xs, lb)
                propagate(f"{path}.{exponent}", -fa[0], -fb[0])
                propagate(f"{path}.{rmse}", fa[2], fb[2])
                if r2:
                    propagate(f"{path}.{r2}", fa[1], fb[1])
            if fit["periodic_exponential"] and efit["periodic_exponential"]:
                pa, pb = fit["periodic_exponential"], efit["periodic_exponential"]
                propagate(path + ".periodic_exponential.log_rmse", pa["log_rmse"], pb["log_rmse"])

                # The amplitude is extrapolated to d=0 and is correlated with the
                # fitted rate. Compare the fitted curves over the actual fit window.
                def curve(p, d):
                    return math.log(p["amplitude"]) + logadd(-p["rate"] * d, -p["rate"] * (L - d))

                curve_diff = max(abs(curve(pa, d) - curve(pb, d)) for d in ds)
                if curve_diff > 1e-6:
                    errors.append(f"{path}.periodic_exponential: fitted curves differ by {curve_diff}")
                else:
                    # Allow a small correlated shift of the extrapolated amplitude,
                    # capped at 1e-6 relative; the fitted curve itself is checked above.
                    propagated[path + ".periodic_exponential.amplitude"] = 9e-7 * abs(pb["amplitude"])

        # Recompute minimum ratios at L=14 from the detailed bounds.
        def minima(e):
            all_ratios, dual, primary = [], [], []
            for row in e["spatial"]:
                for k, I, bound in row_bounds(row):
                    if bound["ratio"] is not None:
                        ratio = I / (abs(bound["C"]) ** 2 / 2)
                        all_ratios.append(ratio)
                        if k.startswith("wvhc."):
                            dual.append(ratio)
                        if k == "wvhc." + e["fits"]["primary_correlator"]:
                            primary.append(ratio)
            return dict(minimum_ratio=min(all_ratios), minimum_dual_ratio=min(dual),
                        minimum_primary_ratio=min(primary))

        ma, mb = minima(m), minima(q)
        for prefix, e, expected in (
            (f"main.{model}", m, ma),
            (f"finite_size.14.{model}", new["finite_size"]["14"][model], ma),
        ):
            for k, value in expected.items():
                require(math.isclose(e["wvhc_summary"][k], value, rel_tol=1e-10, abs_tol=1e-12),
                        f"Inconsistent minimum ratio {prefix}.wvhc_summary.{k}")
                propagate(f"{prefix}.wvhc_summary.{k}", value, mb[k])

    # The XX excited eigenvectors within a degenerate multiplet depend on the
    # eigensolver. Compare basis-invariant sums over each complete multiplet.
    sa, sb = new["main"]["XX"]["low_spectrum"], ref["main"]["XX"]["low_spectrum"]
    ga, gb = multiplets(sa), multiplets(sb)
    require(ga == gb, "XX multiplet structure differs from reference")
    for group in gb:
        if len(group) == 1:
            continue
        wa, wb = multiplet_weights(sa, group), multiplet_weights(sb, group)
        if group[-1] == len(sb) - 1:
            # The recorded spectrum ends inside this degenerate eigenspace.
            # Only the allowed magnetization sectors are invariant for a partial set.
            for i in group:
                allowed = {k for k, w in wb.items() if w > 1e-8}
                require(set(sa[i]["magnetization_weights"]) <= allowed,
                        f"XX level {i} has an unexpected magnetization sector")
        else:
            for k in wa.keys() | wb.keys():
                require(close(wa.get(k, 0.0), wb.get(k, 0.0), 1e-6, RTOL),
                        f"XX multiplet {group} magnetization weight {k} differs from reference")
            ma = sum(sa[i]["magnetization"] for i in group)
            mb = sum(sb[i]["magnetization"] for i in group)
            require(close(ma, mb, 1e-6, RTOL), f"XX multiplet {group} magnetization differs from reference")
        for i in group:
            prefix = f"main.XX.low_spectrum[{i}]"
            skipped.add(prefix + ".magnetization")
            skipped.add(prefix + ".magnetization_weights")

    def walk(a, b, path):
        if path == "runtime_seconds":
            return
        if path in skipped:
            stats["special"] += 1
            if a is not None and not path.endswith(".status") and not path.endswith(".magnetization_weights"):
                require(number(a), f"{path}: non-numeric or non-finite value")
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
            if isinstance(b, int):
                if type(a) is not int or a != b:
                    errors.append(f"{path}: {a!r} != reference {b!r}")
                return
            limit = residual_limit(path)
            if limit is not None:
                if not (0 <= a < limit and 0 <= b < limit):
                    errors.append(f"{path}: residual exceeds {limit}: {a!r}, reference {b!r}")
                return
            tolerance = ATOL + RTOL * abs(b)
            if path in propagated:
                # The derived value has already been checked against its own inputs.
                tolerance += propagated[path] * (1 + 1e-8) + 1e-12 * abs(b)
            if d > tolerance:
                errors.append(f"{path}: {a!r} != reference {b!r}")
        elif a != b or type(a) is not type(b):
            errors.append(f"{path}: {a!r} != reference {b!r}")

    walk(new, ref, "")
    if errors:
        raise ValueError(f"{len(errors)} differences from reference:\n" + "\n".join(errors))
    print(f"PASS: reference comparison; {stats['numeric']} numeric values, "
          f"{stats['different']} bitwise-different values, max absolute difference {stats['max_abs']:.6e}"
          + (f" at {stats['max_path']}" if stats["different"] else "")
          + f"; atol={ATOL:g}, rtol={RTOL:g}; {stats['special']} noise-level or basis-dependent entries "
          "checked separately (runtime_seconds excluded)")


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
