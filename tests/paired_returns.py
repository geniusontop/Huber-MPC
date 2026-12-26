"""Check paired reactor returns and jacket offsets directly from the S1 trial records."""

import csv
import gzip
import math
from pathlib import Path
from statistics import fmean, stdev, variance


DATA = Path(__file__).resolve().parents[1] / "results/sensitivity/raw.csv.gz"
METHODS = ("Huber", "Matched", "Retuned")
MEASURES = ("I1", "I2", "peak_J")
TOL = 1e-9


def check(condition, message):
    if not condition:
        raise ValueError(message)


def read_returns():
    """Pair by scenario and trial ID, checking all draws before excluding failures."""
    successes = {case: {method: {} for method in METHODS} for case in ("jump", "joint")}
    seen = set()
    with gzip.open(DATA, "rt", encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            case, method = row["scenario"], row["method"]
            if case not in successes or method not in METHODS:
                continue
            trial = int(row["trial"])
            key = case, method, trial
            check(0 <= trial < 1000 and key not in seen, f"Invalid or repeated trial {key}")
            seen.add(key)
            ok = float(row["ok"])
            check(ok in (0, 1), f"Invalid return flag for {key}")
            if ok:
                values = {k: float(row[k]) for k in MEASURES}
                check(all(math.isfinite(v) and v >= 0 for v in values.values()),
                      f"Invalid jacket measurement for {key}")
                successes[case][method][trial] = values
    check(len(seen) == 2 * len(METHODS) * 1000, "Missing paired trial records")
    return successes["jump"], successes["joint"]


def both_lower(candidate, reference, trials):
    return sum(all(reference[i][k] - candidate[i][k] > TOL for k in ("I1", "I2"))
               for i in trials)


def check_jumps(jump):
    h, m, r = (jump[name] for name in METHODS)
    check(len(h) == 735 and len(m) == 926 and h.keys() <= m.keys() == r.keys(),
          "Unexpected jump return counts or paired trial IDs")
    common = h.keys() & m.keys()
    means = {name: {k: fmean(data[i][k] for i in common) for k in MEASURES}
             for name, data in jump.items()}
    counts = ", ".join(f"{name} {len(jump[name])}" for name in METHODS)
    print(f"Temperature jump returns per 1000 trials ({counts})")
    print(f"Means over the same {len(common)} returns, reductions relative to Huber")
    print("Method     I1 (K min)  I2 (K^2 min)  Peak (K)    I1 drop    I2 drop   Both lower")
    expected = {
        "Huber":   (0.7375, 0.1170, 0.212, 0.0, 0.0, 0),
        "Matched": (0.7050, 0.1060, 0.215, 4.4, 9.4, 123),
        "Retuned": (0.1501, 0.0399, 0.293, 79.7, 65.9, 735),
    }
    for name in METHODS:
        avg = means[name]
        # Use ratios of means on identical trial IDs, including ties in both means.
        d1, d2 = (100 * (1 - avg[k] / means["Huber"][k]) for k in ("I1", "I2"))
        count = both_lower(jump[name], h, common)
        result = (round(avg["I1"], 4), round(avg["I2"], 4), round(avg["peak_J"], 3),
                  round(d1, 1), round(d2, 1), count)
        check(result == expected[name], f"Unexpected {name} comparison {result}")
        check(all(jump[name][i][k] - h[i][k] <= TOL for i in common for k in ("I1", "I2")),
              f"{name} increased a jacket integral relative to Huber")
        print(f"{name:<9} {avg['I1']:>10.6f} {avg['I2']:>13.6f} {avg['peak_J']:>9.6f}"
              f" {d1:>9.1f}% {d2:>9.1f}% {count:>12}")
    paired = m.keys() & r.keys()
    lower = both_lower(r, m, paired)
    check(lower == 926, f"Retuned lowered both integrals versus Matched on {lower} trials")
    print(f"Retuned lowered both integrals versus Matched on {lower}/{len(paired)} returns.")
    print(f"Strict decreases exceed {TOL:g} in each integral's units.")


def check_intervals(huber, matched):
    """Approximate pointwise 95% intervals conditional on both controllers returning."""
    ids = sorted(huber.keys() & matched.keys())
    n = len(ids)
    check(n == 735, f"Expected 735 Huber and Matched returns, found {n}")
    t = 1.9632012070799254  # scipy.stats.t.ppf(0.975, 734)
    with DATA.with_name("paired.csv").open(encoding="utf-8", newline="") as stream:
        summary, = (r for r in csv.DictReader(stream)
                    if r["case"] == "jump" and r["reference"] == "Huber")
    check(int(summary["both"]) == n, "Incorrect paired.csv return count")
    expected = {"I1": (3.24664010, 5.50313749), "I2": (7.17957605, 11.47380050)}
    print(f"Approximate pointwise 95% intervals for Matched versus Huber ({n} pairs)")
    for k, limits in expected.items():
        x = [huber[i][k] for i in ids]
        y = [matched[i][k] for i in ids]
        d = [yi - xi for xi, yi in zip(x, y)]
        change = fmean(d)
        margin = t * stdev(d) / math.sqrt(n)
        for field, value in (("diff", change), ("lo", change - margin), ("hi", change + margin)):
            check(math.isclose(value, float(summary[f"{k}_{field}"]), abs_tol=1e-12),
                  f"{k} paired difference disagrees with paired.csv field {field}")

        # Fieller inversion for r = E[Y]/E[X]. Solve a*r^2 - 2*b*r + c <= 0.
        mx, my = fmean(x), fmean(y)
        cov = math.fsum((xi - mx) * (yi - my) for xi, yi in zip(x, y)) / (n - 1)
        q = t**2 / n
        a, b, c = mx**2 - q * variance(x), mx * my - q * cov, my**2 - q * variance(y)
        check(a > 0 and b * b >= a * c, f"{k} has no bounded Fieller interval")
        root = math.sqrt(b * b - a * c)
        # Mapping to percent reduction reverses the order of the two ratio limits.
        lo, hi = 100 * (1 - (b + root) / a), 100 * (1 - (b - root) / a)
        check(abs(lo - limits[0]) < 1e-7 and abs(hi - limits[1]) < 1e-7,
              f"Unexpected {k} reduction interval [{lo}, {hi}]")
        unit = "K min" if k == "I1" else "K^2 min"
        print(f"{k} reduction {100 * (1 - my / mx):.2f}% [{lo:.2f}%, {hi:.2f}%], "
              f"difference {change:.6f} [{change - margin:.6f}, {change + margin:.6f}] {unit}")


def check_combined(joint):
    h, m, r = (set(joint[name]) for name in METHODS)
    kept, added = len(h & r), len(r - h)
    check(h == m and len(h) == 3 and (kept, added) == (2, 55),
          f"Unexpected combined returns with {kept} retained and {added} added")
    print(f"Under combined uncertainty Huber and Matched shared {len(h)}/1000 returns.")
    print(f"Retuned retained {kept}/{len(h)} and added {added}, for {len(r)}/1000 returns.")


if __name__ == "__main__":
    jumps, combined = read_returns()
    check_jumps(jumps)
    check_intervals(jumps["Huber"], jumps["Matched"])
    check_combined(combined)
