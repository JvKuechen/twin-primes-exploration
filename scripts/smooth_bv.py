"""
Task 20: Smooth-moduli Bombieri-Vinogradov for F-I primes.

Zhang's argument doesn't need BV for ALL moduli -- only for SMOOTH
moduli (products of small primes).  A number q is "y-smooth" if all
its prime factors are <= y.

We compute the BV sum restricted to smooth moduli and check if theta
exceeds 1/2.  This is the actual input Zhang's proof needs.

Key parameter: y = N^delta for small delta (Zhang used delta ~ 1/1168).
We test several delta values.

Output:
  output/smooth_bv.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from math import gcd
from itertools import combinations_with_replacement

OUTPUT = Path("output")


def euler_phi(n):
    result = n
    p = 2
    temp = n
    while p * p <= temp:
        if temp % p == 0:
            while temp % p == 0:
                temp //= p
            result -= result // p
        p += 1
    if temp > 1:
        result -= result // temp
    return result


def generate_smooth_moduli(small_primes, max_q):
    """Generate all y-smooth numbers up to max_q (products of small_primes)."""
    smooth = {1}
    for p in small_primes:
        new = set()
        for s in smooth:
            val = s * p
            while val <= max_q:
                new.add(val)
                val *= p
        smooth |= new
    # Remove 1 and 2 (trivial moduli)
    smooth.discard(1)
    smooth.discard(2)
    return sorted(smooth)


def sieve_small(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    for i in range(2, int(limit**0.5) + 1):
        if ip[i]:
            ip[i*i::i] = False
    return np.nonzero(ip)[0]


def local_density_fast(q):
    """Compute local density of a^2+b^4 mod q using loop (works for any q)."""
    counts = np.zeros(q, dtype=np.int64)
    for b in range(q):
        b4 = pow(b, 4, q)
        for a in range(q):
            v = (a * a + b4) % q
            counts[v] += 1
    return counts.astype(np.float64)


def compute_smooth_bv(primes, smooth_moduli, use_local_density_up_to=200):
    """Compute BV sum over smooth moduli with local density correction."""
    n_p = len(primes)
    n_mod = len(smooth_moduli)

    chi2_values = np.zeros(n_mod)
    disc_values = np.zeros(n_mod)

    for idx, q in enumerate(smooth_moduli):
        q = int(q)
        phi_q = euler_phi(q)
        if phi_q == 0:
            continue

        res = (primes % q).astype(np.int32)
        obs = np.bincount(res, minlength=q).astype(np.float64)

        coprime = np.array([gcd(r, q) == 1 for r in range(q)])

        if q <= use_local_density_up_to:
            ld = local_density_fast(q)
            ld_coprime = ld.copy()
            ld_coprime[~coprime] = 0
            total_ld = ld_coprime.sum()
            if total_ld > 0:
                exp = n_p * ld_coprime / total_ld
            else:
                exp = np.zeros(q)
                exp[coprime] = n_p / phi_q
        else:
            exp = np.zeros(q)
            exp[coprime] = n_p / phi_q

        mask = coprime & (exp > 0)
        if mask.sum() > 0:
            chi2 = float(np.sum((obs[mask] - exp[mask])**2 / exp[mask]))
            chi2_values[idx] = chi2 / max(phi_q - 1, 1)

        disc = np.abs(obs - exp)
        disc[~coprime] = 0
        disc_values[idx] = disc.max()

    return chi2_values, disc_values


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Load F-I primes
    print("Loading F-I data ...")
    data = np.load(OUTPUT / "fi_deep_data.npz")
    primes = data["primes"]
    is_twin = data["is_twin"]
    n_fi = len(primes)
    N = int(primes[-1])
    logN = np.log(N)

    print(f"  {n_fi:,} F-I primes, N = {N:,}")
    print(f"  log N = {logN:.2f}")

    ref = n_fi / logN**2
    print(f"  pi_FI / (log N)^2 = {ref:,.0f}")

    # Test several smoothness bounds
    small_primes_all = sieve_small(1000)

    results = {}

    for delta_pct in [1, 2, 3, 5, 7, 10, 15, 20]:
        delta = delta_pct / 100.0
        y = int(N ** delta)
        y = max(y, 3)

        small_primes = small_primes_all[small_primes_all <= y]
        if len(small_primes) == 0:
            continue

        # Generate smooth moduli up to N^{0.55}
        Q_max = min(int(N ** 0.55), 500000)
        smooth = generate_smooth_moduli(small_primes.tolist(), Q_max)

        if len(smooth) == 0:
            continue

        print(f"\n  delta={delta:.2f}: y={y}, "
              f"{len(small_primes)} small primes, "
              f"{len(smooth)} smooth moduli up to {smooth[-1]:,}")

        # Compute BV
        chi2, disc = compute_smooth_bv(primes, smooth,
                                       use_local_density_up_to=300)

        bv_cumsum = np.cumsum(disc)
        smooth_arr = np.array(smooth)
        theta_arr = np.log(smooth_arr.astype(float)) / logN

        # Where does BV exceed threshold?
        exceeded = bv_cumsum > ref
        if exceeded.any():
            theta_cross = theta_arr[np.argmax(exceeded)]
        else:
            theta_cross = theta_arr[-1]

        # Chi2 quality at different ranges
        large_mask = smooth_arr > 1000
        chi2_large = chi2[large_mask].mean() if large_mask.any() else 0

        print(f"    BV sum at max Q: {bv_cumsum[-1]:,.0f} vs threshold {ref:,.0f}")
        print(f"    Theta at crossover: {theta_cross:.4f}")
        print(f"    Chi2 quality (q>1000): {chi2_large:.3f}")

        if bv_cumsum[-1] < ref:
            print(f"    --> BV sum BELOW threshold through theta={theta_arr[-1]:.3f}!")
            print(f"    --> SMOOTH BV holds at this delta!")

        results[delta_pct] = {
            "delta": delta, "y": y,
            "smooth": smooth_arr, "theta": theta_arr,
            "bv_cumsum": bv_cumsum, "chi2": chi2,
            "theta_cross": theta_cross, "chi2_large": chi2_large,
        }

    # ================================================================
    # Summary
    # ================================================================
    print("\n" + "=" * 65)
    print("SUMMARY: Smooth BV level of distribution")
    print("=" * 65)
    print(f"{'delta':>6} {'y':>8} {'#smooth':>8} {'max theta':>10} "
          f"{'BV/ref':>8} {'theta_cross':>12} {'chi2(>1k)':>10}")
    print("-" * 65)
    for dpct in sorted(results.keys()):
        r = results[dpct]
        bv_final = r["bv_cumsum"][-1]
        n_smooth = len(r["smooth"])
        max_theta = r["theta"][-1] if len(r["theta"]) > 0 else 0
        print(f"{r['delta']:>6.2f} {r['y']:>8} {n_smooth:>8} "
              f"{max_theta:>10.4f} {bv_final/ref:>8.1f} "
              f"{r['theta_cross']:>12.4f} {r['chi2_large']:>10.3f}")

    # Key question: for any delta, does smooth BV hold past theta = 0.5?
    print(f"\nTarget: theta_cross > 0.5000")
    for dpct in sorted(results.keys()):
        r = results[dpct]
        if r["theta_cross"] > 0.48:
            print(f"  delta={r['delta']:.2f}: theta_cross = "
                  f"{r['theta_cross']:.4f} {'<-- CLOSE!' if r['theta_cross'] > 0.49 else ''}")

    print("=" * 65)

    # ================================================================
    # Plot
    # ================================================================
    print("\nPlotting ...")
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    # (a) BV sum vs theta for different delta
    ax = axes[0]
    colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(results)))
    for i, dpct in enumerate(sorted(results.keys())):
        r = results[dpct]
        if len(r["theta"]) > 0:
            step = max(1, len(r["theta"]) // 2000)
            ax.plot(r["theta"][::step], r["bv_cumsum"][::step] / ref,
                    color=colors[i], lw=1, alpha=0.8,
                    label=f"delta={r['delta']:.2f}")
    ax.axhline(1.0, color="red", ls="--", lw=1.5, label="Threshold")
    ax.axvline(0.5, color="black", ls=":", lw=1, alpha=0.5, label="theta=1/2")
    ax.set_xlabel("theta = log(Q) / log(N)")
    ax.set_ylabel("BV sum / [pi_FI / (ln N)^2]")
    ax.set_title("Smooth-moduli BV sum (lower = better)")
    ax.legend(fontsize=7, ncol=2)
    ax.set_ylim(0, 10)

    # (b) Chi2 quality by delta
    ax = axes[1]
    deltas = [results[d]["delta"] for d in sorted(results.keys())]
    chi2s = [results[d]["chi2_large"] for d in sorted(results.keys())]
    ax.bar(range(len(deltas)), chi2s, color="steelblue", alpha=0.7)
    ax.set_xticks(range(len(deltas)))
    ax.set_xticklabels([f"{d:.2f}" for d in deltas], fontsize=8)
    ax.axhline(1.0, color="red", ls="--", lw=1, label="Expected (1.0)")
    ax.set_xlabel("delta (smoothness bound N^delta)")
    ax.set_ylabel("Mean chi2 / expected (q > 1000)")
    ax.set_title("Equidistribution quality for smooth moduli")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "smooth_bv.png", dpi=150)
    print(f"  saved output/smooth_bv.png")

    plt.close("all")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
