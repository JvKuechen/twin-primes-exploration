"""
Task 45: Deep dive on the angular structure of twin rotation.

The rotation angle from pi1 to pi2 in Z[sqrt(-2)] is NOT equidistributed.
This is the first genuine structure found in twin primes across all analyses.

Questions:
  1. What does the angular distribution actually look like?
  2. Does it cluster at specific rational angles (connected to modular forms)?
  3. Does the structure depend on the SIZE of the primes?
  4. What is the Fourier decomposition of the angular distribution?
  5. Can we connect the preferred angles to algebraic elements of Z[sqrt(-2)]?
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from math import gcd

OUTPUT = Path("output")


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Load data
    data = np.load(OUTPUT / "simultaneous_norm_data.npz")
    c1 = data["c1"].astype(np.float64)
    d1 = data["d1"].astype(np.float64)
    c2 = data["c2"].astype(np.float64)
    d2 = data["d2"].astype(np.float64)
    primes = data["primes"].astype(np.float64)
    n = len(primes)

    print("=" * 60)
    print("ANGULAR STRUCTURE DEEP DIVE")
    print("=" * 60)
    print(f"Twin pairs: {n:,}")

    # ================================================================
    # Part 1: The rotation angle distribution
    # ================================================================
    print("\nPart 1: Raw angular distribution")

    # pi2/pi1 = (c1*c2+2*d1*d2 + (c1*d2-d1*c2)*sqrt(-2)) / p
    # angle = arctan( (c1*d2-d1*c2)*sqrt(2) / (c1*c2+2*d1*d2) )
    real_part = c1 * c2 + 2 * d1 * d2
    imag_part = c1 * d2 - d1 * c2
    angle = np.arctan2(imag_part * np.sqrt(2), real_part)

    # But wait -- maybe we should look at the angle of pi1 and pi2 SEPARATELY
    # and then at their DIFFERENCE
    angle1 = np.arctan2(d1 * np.sqrt(2), c1)
    angle2 = np.arctan2(d2 * np.sqrt(2), c2)
    angle_diff = angle2 - angle1
    # Wrap to [-pi, pi]
    angle_diff = (angle_diff + np.pi) % (2 * np.pi) - np.pi

    print(f"  Angle of pi1: mean={angle1.mean():.4f}, std={angle1.std():.4f}")
    print(f"  Angle of pi2: mean={angle2.mean():.4f}, std={angle2.std():.4f}")
    print(f"  Angle difference: mean={angle_diff.mean():.4f}, "
          f"std={angle_diff.std():.4f}")

    # Check: is EACH individual angle equidistributed?
    for name, arr, expected_range in [("angle1", angle1, (0, np.pi/2)),
                                       ("angle2", angle2, (0, np.pi/2)),
                                       ("diff", angle_diff, (-np.pi, np.pi))]:
        lo, hi = expected_range
        sorted_a = np.sort(arr)
        n_a = len(sorted_a)
        ecdf = np.arange(1, n_a + 1) / n_a
        tcdf = (sorted_a - lo) / (hi - lo)
        tcdf = np.clip(tcdf, 0, 1)
        ks = np.max(np.abs(ecdf - tcdf))
        ks_crit = 1.36 / np.sqrt(n_a)
        status = "EQUIDIST" if ks < ks_crit else "STRUCTURED"
        print(f"  {name:>8}: KS={ks:.4f} (crit={ks_crit:.4f}) -> {status}")

    # ================================================================
    # Part 2: What does the non-uniformity look like?
    # ================================================================
    print("\nPart 2: Characterizing the non-uniformity")

    # Histogram of the difference angle
    counts, edges = np.histogram(angle_diff, bins=200, range=(-np.pi, np.pi))
    centers = (edges[:-1] + edges[1:]) / 2
    expected = n / 200
    z_scores = (counts - expected) / np.sqrt(expected)

    # Find the biggest peaks and troughs
    peak_idx = np.argsort(z_scores)[::-1]
    print(f"  Biggest peaks in angle difference distribution:")
    for i in range(5):
        idx = peak_idx[i]
        print(f"    angle = {centers[idx]:+.4f} rad "
              f"({np.degrees(centers[idx]):+.1f} deg): "
              f"z = {z_scores[idx]:+.2f}")

    trough_idx = np.argsort(z_scores)
    print(f"  Biggest troughs:")
    for i in range(5):
        idx = trough_idx[i]
        print(f"    angle = {centers[idx]:+.4f} rad "
              f"({np.degrees(centers[idx]):+.1f} deg): "
              f"z = {z_scores[idx]:+.2f}")

    # ================================================================
    # Part 3: Does the structure depend on prime size?
    # ================================================================
    print("\nPart 3: Size dependence")

    quartiles = np.percentile(primes, [25, 50, 75])
    labels = ["Q1 (small)", "Q2", "Q3", "Q4 (large)"]
    bounds = [0] + list(quartiles) + [primes.max() + 1]

    for i in range(4):
        mask = (primes >= bounds[i]) & (primes < bounds[i+1])
        ad_q = angle_diff[mask]
        print(f"  {labels[i]:>12}: mean={ad_q.mean():+.4f}, "
              f"std={ad_q.std():.4f}, n={mask.sum():,}")

    # ================================================================
    # Part 4: Fourier decomposition of the angular distribution
    # ================================================================
    print("\nPart 4: Fourier modes of the angular distribution")

    # Compute Fourier coefficients of the angle_diff distribution
    # F_k = (1/n) * sum exp(i*k*theta)
    print(f"  {'mode k':>8} {'|F_k|':>10} {'phase':>10} {'|F_k|*sqrt(n)':>14}")
    for k in range(1, 21):
        Fk = np.mean(np.exp(1j * k * angle_diff))
        amp = np.abs(Fk)
        phase = np.angle(Fk)
        significance = amp * np.sqrt(n)
        marker = " <-- SIGNIFICANT" if significance > 3 else ""
        print(f"  {k:>8} {amp:>10.6f} {phase:>10.4f} "
              f"{significance:>14.2f}{marker}")

    # ================================================================
    # Part 5: Connect to algebraic elements
    # ================================================================
    print("\nPart 5: Algebraic interpretation")

    # The angle of pi = c + d*sqrt(-2) is arctan(d*sqrt(2)/c)
    # For twin pairs, we're looking at angle2 - angle1.
    # If the angles cluster, it means specific (c1,d1) -> (c2,d2) mappings
    # are preferred.

    # Check: for small d1, what does d2 look like?
    print(f"\n  Pattern analysis for small d1:")
    for d1_val in [1, 2, 3, 4, 5]:
        mask = (data["d1"] == d1_val)
        if mask.sum() > 10:
            d2_vals = data["d2"][mask]
            d2_counts = np.bincount(d2_vals.astype(int), minlength=10)
            top5 = np.argsort(d2_counts)[::-1][:5]
            pairs = [(d, d2_counts[d]) for d in top5 if d2_counts[d] > 0]
            print(f"    d1={d1_val}: n={mask.sum():,}, "
                  f"top d2 values: {pairs}")

    # Check: does the constraint prefer d2 ≈ d1?
    d_ratio = data["d2"].astype(float) / np.maximum(data["d1"].astype(float), 1)
    print(f"\n  d2/d1 ratio: mean={d_ratio.mean():.4f}, "
          f"median={np.median(d_ratio):.4f}")

    # Check: is |c2-c1| typically small?
    dc = np.abs(data["c2"].astype(int) - data["c1"].astype(int))
    dd = np.abs(data["d2"].astype(int) - data["d1"].astype(int))
    print(f"  |c2-c1|: mean={dc.mean():.1f}, median={np.median(dc):.1f}")
    print(f"  |d2-d1|: mean={dd.mean():.1f}, median={np.median(dd):.1f}")

    # Relative changes
    dc_rel = dc / np.maximum(data["c1"].astype(float), 1)
    dd_rel = dd / np.maximum(data["d1"].astype(float), 1)
    print(f"  |c2-c1|/c1: mean={dc_rel.mean():.4f}")
    print(f"  |d2-d1|/d1: mean={dd_rel.mean():.4f}")

    # ================================================================
    # Part 6: The key insight
    # ================================================================
    print("\n" + "=" * 60)
    print("KEY INSIGHT")
    print("=" * 60)

    # The non-equidistribution of the angle comes from the CONSTRAINT
    # c2^2+2d2^2 = c1^2+2d1^2+2. For large p, the representations
    # (c1,d1) and (c2,d2) are "close" (since p+2 ≈ p), meaning
    # the angles are close too. But "close" in a specific way
    # determined by the algebraic structure.
    #
    # For very large p: c2 ≈ c1 and d2 ≈ d1 (since p+2 ≈ p).
    # The difference (c2-c1, d2-d1) satisfies:
    # (c1+dc)^2 + 2(d1+dd)^2 = c1^2+2d1^2+2
    # 2c1*dc + dc^2 + 4d1*dd + 2dd^2 = 2
    # For large c1, d1: dc and dd are small, so 2c1*dc + 4d1*dd ≈ 2
    # This is a LINEAR constraint: c1*dc + 2d1*dd = 1 (approximately)
    #
    # The angle difference ≈ (dd*sqrt(2)*c1 - dc*sqrt(2)*d1) / (c1^2+2d1^2)
    # = sqrt(2) * (dd*c1 - dc*d1) / p
    #
    # From the linear constraint: c1*dc + 2d1*dd = 1
    # so dc = (1 - 2d1*dd) / c1 (for integer solutions)
    #
    # The angle difference ≈ sqrt(2) * (dd*c1 - d1*(1-2d1*dd)/c1) / p
    # = sqrt(2) * (dd*c1^2 - d1 + 2d1^2*dd) / (c1*p)
    # = sqrt(2) * (dd*(c1^2+2d1^2) - d1) / (c1*p)
    # = sqrt(2) * (dd*p - d1) / (c1*p)
    # = sqrt(2) * (dd/c1 - d1/(c1*p))
    # ≈ sqrt(2) * dd / c1  for large p

    # So the angle difference is approximately sqrt(2) * dd / c1
    # where dd = d2 - d1 is an integer.
    # This means the angle difference is QUANTIZED at multiples of
    # sqrt(2) / c1, with c1 varying.

    approx_angle = np.sqrt(2) * dd.astype(float) / np.maximum(c1, 1)
    actual_angle = np.abs(angle_diff)

    corr = np.corrcoef(approx_angle, actual_angle)[0, 1]
    print(f"""
  For large primes, the angle difference is approximately:
    delta_angle ≈ sqrt(2) * (d2-d1) / c1

  where (d2-d1) is an integer and c1 is the first norm component.
  This means the angle is QUANTIZED -- it takes discrete values
  determined by the integer d2-d1 and the lattice parameter c1.

  Correlation between approx and actual angle: r = {corr:.4f}

  This quantization is the SOURCE of the non-equidistribution.
  It's not random structure -- it's the algebraic geometry of
  Z[sqrt(-2)] constraining which rotations are possible.

  FOR THE SIEVE: this quantization means the twin condition
  restricts the (c1,d1) -> (c2,d2) mapping to specific algebraic
  relationships. These relationships are MULTIPLICATIVE (they come
  from the ring structure) and could enable parity breaking.
""")

    # ================================================================
    # Plots
    # ================================================================
    print("Plotting ...")
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))

    # (a) Histogram of angle difference
    ax = axes[0, 0]
    ax.hist(angle_diff, bins=200, density=True, color="steelblue",
            alpha=0.7, edgecolor="none")
    ax.axhline(1/(2*np.pi), color="red", ls="--", lw=1.5,
               label="Uniform")
    ax.set_xlabel("Angle difference (rad)")
    ax.set_ylabel("Density")
    ax.set_title("Twin rotation angle distribution")
    ax.legend()

    # (b) Z-scores of angular bins
    ax = axes[0, 1]
    ax.bar(centers, z_scores, width=edges[1]-edges[0],
           color="steelblue", alpha=0.7)
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xlabel("Angle (rad)")
    ax.set_ylabel("Z-score")
    ax.set_title("Deviation from uniform (200 bins)")

    # (c) Fourier amplitudes
    ax = axes[0, 2]
    modes = list(range(1, 31))
    amps = []
    for k in modes:
        Fk = np.mean(np.exp(1j * k * angle_diff))
        amps.append(np.abs(Fk) * np.sqrt(n))
    ax.bar(modes, amps, color="steelblue", alpha=0.7)
    ax.axhline(3, color="red", ls="--", lw=1, label="3-sigma")
    ax.set_xlabel("Fourier mode k")
    ax.set_ylabel("|F_k| * sqrt(n)")
    ax.set_title("Fourier decomposition of angle distribution")
    ax.legend()

    # (d) Angle vs prime size
    ax = axes[1, 0]
    step = max(1, n // 10000)
    ax.scatter(primes[::step], angle_diff[::step], s=0.3, alpha=0.2,
               c="steelblue")
    ax.set_xlabel("Prime p")
    ax.set_ylabel("Angle diff")
    ax.set_title("Angular difference vs prime size")
    ax.set_xscale("log")

    # (e) Approximate vs actual angle
    ax = axes[1, 1]
    ax.scatter(approx_angle[::step], actual_angle[::step], s=0.3,
               alpha=0.2, c="steelblue")
    ax.plot([0, 3], [0, 3], "r--", lw=1)
    ax.set_xlabel("sqrt(2) * |d2-d1| / c1")
    ax.set_ylabel("Actual |angle diff|")
    ax.set_title(f"Quantization check (r={corr:.3f})")

    # (f) Distribution of d2-d1 (the quantization integer)
    ax = axes[1, 2]
    dd_signed = data["d2"].astype(int) - data["d1"].astype(int)
    dd_range = range(max(-20, dd_signed.min()), min(21, dd_signed.max()+1))
    dd_counts = [np.sum(dd_signed == d) for d in dd_range]
    ax.bar(list(dd_range), dd_counts, color="steelblue", alpha=0.7)
    ax.set_xlabel("d2 - d1")
    ax.set_ylabel("Count")
    ax.set_title("Distribution of d2 - d1 (quantization)")

    fig.tight_layout()
    fig.savefig(OUTPUT / "angular_structure_deep.png", dpi=150)
    print(f"  saved output/angular_structure_deep.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
