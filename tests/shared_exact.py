"""Verify the shared-budget examples and the axis and diagonal in Figure 5."""
import csv
from fractions import Fraction as F
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check_unequal_thresholds():
    a, beta, peak = F(2), F(3, 2), F(1)
    thresholds = (F(1), F(833, 3000))
    gain = a * beta / (1 + beta)
    assert gain == F(6, 5) < a - 1 / a
    # The second coordinate cannot use the full budget under Huber feedback.
    assert beta * thresholds[1] == F(833, 2000) < peak <= beta * thresholds[0]
    x = (F(3, 5), F(3, 10))
    huber = (F(681, 1000), F(319, 1000))
    projected = (F(68, 100), F(32, 100))
    price = F(39, 400)
    assert sum(huber) == sum(projected) == peak
    assert gain * x[0] - projected[0] == gain * x[1] - projected[1] > 0
    ratio = a - gain
    assert 0 < ratio < 1

    def squared(correction):
        successor = [a * r - s for r, s in zip(x, correction)]
        if correction == huber:
            assert all(s + price == beta * min(z, d)
                       for s, z, d in zip(correction, successor, thresholds))
        # The next move is feasible and linear. All later states contract.
        assert gain * sum(successor) < peak
        assert all(0 < ratio * z < d for z, d in zip(successor, thresholds))
        return (sum(s * s for s in correction)
                + gain**2 * sum(z * z for z in successor) / (1 - ratio**2))

    assert squared(huber) == F(195881, 100000) < squared(projected) == F(196, 100)


def check_identical_images():
    """Check the unequal thresholds in Section 5 using exact stationarity."""
    a, beta, budget = F(2), F(5, 2), F(1)
    thresholds = (F(1), F("0.411"))
    gain = a * beta / (1 + beta)
    ratio = a - gain
    assert gain == F(10, 7) < a - 1 / a and ratio == F(4, 7)
    assert min(beta * d for d in thresholds) > budget

    def totals(huber):
        state = (F("0.55"), F("0.41"))
        commands = [(F("0.605"), F("0.395")) if huber else (F("0.6"), F("0.4"))]
        # At steps 1 and 2 both coordinates are active in the projection.
        # For Huber, verify this choice against the Huber KKT conditions.
        j1, j2 = F(0), F(0)
        for i, total in enumerate((F("0.96"), F("0.92"), F("0.84"))):
            assert sum(state) == total
            if i:
                price = (gain * total - budget) / 2
                commands.append(tuple(gain * v - price for v in state))
            c = commands[i]
            assert min(c) > 0 and sum(c) == budget
            state = tuple(a * v - u for v, u in zip(state, c))
            assert min(state) > 0
            if i == 1 and huber:
                assert state == (F("0.44"), F("0.40"))
            if i:
                assert all(v < d for v, d in zip(state, thresholds))
            slope = [beta * (min(v, d) if huber else v)
                     for v, d in zip(state, thresholds)]
            mu = slope[0] - c[0]
            assert mu == slope[1] - c[1] > 0
            if not i and huber:
                assert mu == F("0.6325")
            j1 += sum(c)
            j2 += sum(u * u for u in c)
        assert sum(state) == F("0.68") and gain * sum(state) < budget
        # Subsequent unconstrained geometric tail, summed without truncation.
        j1 += gain * sum(state) / (1 - ratio)
        j2 += gain**2 * sum(v * v for v in state) / (1 - ratio**2)
        return j1, j2

    h1, h2 = totals(True)
    q1, q2 = totals(False)
    assert h1 == q1 == F(79, 15)
    assert h2 == F(1471853, 660000) and q2 == F(368, 165)
    contrast = (2 * (F("0.1")**2 - F("0.105")**2)
                + 2 * gain**2 * (F("0.04")**2 - F("0.035")**2) / (1 - ratio**2))
    assert q2 - h2 == contrast == F(49, 220000)
    print(f"Equal command sets and unequal thresholds: J2(Q) - J2(H) = {q2 - h2}")


def check_equal_peaks():
    data = json.loads((ROOT / "baseline/data/equal_radii.json").read_text())
    assert data["M"] < 7 < 8 < 2 * data["M"]
    assert F(data["Huber"]["J2"]) < F(data["Matched"]["J2"])


def check_shared_grid():
    # Scale the exact free radius in Section 6.2 to the threshold in Figure 5.
    delta, beta, a, peak = F(3, 2), F(1, 40), F(19, 10), F(1, 2)
    free = delta * F(274360, 927931)
    outer = peak / (a - 1)
    assert beta * delta * sum(a**i for i in range(4)) > peak
    assert free < F(1, 2) < outer < 2 * free
    observed = {}
    with (ROOT / "shared/data/grid.csv").open(newline="") as source:
        for row in csv.DictReader(source):
            if F(row["beta"]) != beta or F(row["delta"]) != delta:
                continue
            x, y = F(row["x"]), F(row["y"])
            assert (x, y) not in observed
            assert x + y < outer and row["Q_status"] == "returned"
            status = row["H_status"]
            if x + y < free:
                assert status == "returned"
            if x == 0 or y == 0:
                assert status == ("returned" if x + y < free else "outside")
            if x == y:
                assert x + y < min(2 * free, outer) and status == "returned"
            observed[x, y] = status
    assert set(observed) == {(F(i, 200), F(j, 200))
                             for i in range(112) for j in range(112 - i)}
    assert observed[F(1, 2), 0] == "outside"
    assert observed[F(1, 4), F(1, 4)] == "returned"
    assert list(observed.values()).count("returned") == 5772


if __name__ == "__main__":
    check_equal_peaks()
    check_identical_images()
    check_unequal_thresholds()
    check_shared_grid()
    print("All three counterexamples and the Figure 5 basin checks passed.")
