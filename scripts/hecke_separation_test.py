"""
Tasks 49+51: Does Hecke weighting separate twins from non-twins?
Plus adversarial review of the approach.

THE KEY TEST: For all primes p = 1 mod 8 representable as c^2+2d^2:
  - Compute theta = arctan(d*sqrt(2)/c) for each prime
  - Split into: twin primes (p+2 also prime) vs non-twin primes
  - Is the ANGULAR DISTRIBUTION different between the two groups?

If yes: the Hecke character carries twin-detecting information.
If no: the 0.81 correlation is trivially explained by the constraint.

ADVERSARIAL ATTACK: The 0.81 correlation between angles of p and p+2
might be TRIVIALLY explained by the fact that p and p+2 are close in
value. Two numbers differing by 2 will have SIMILAR representations
just because they're similar in size. The angle depends on d/c, and
if both p and p+2 have similar d/c ratios, that's not surprising.

To test: compare the twin angle correlation with a CONTROL group --
pairs (p, p+k) for k != 2 where p+k is also prime. If the 0.81
correlation is similar for k=4, 6, 8, then it's just a proximity
effect, not special to twins.
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
LIMIT = 10**7


def find_norm_rep(p):
    """Find (c, d) with c^2 + 2*d^2 = p, or None."""
    d_max = int(np.sqrt(p / 2)) + 1
    for d in range(0, d_max + 1):
        rem = p - 2 * d * d
        if rem < 0:
            break
        c = int(gmpy2.isqrt(rem))
        if c * c == rem and c > 0:
            return (c, d)
    return None


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(ip.shape[0]**0.5) + 1, 2):
        if ip[i]:
            ip[i*i::2*i] = False
    return ip


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("HECKE SEPARATION TEST + ADVERSARIAL REVIEW")
    print("=" * 60)

    # Sieve primes
    print(f"\nSieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 300)

    # Find all primes p = 1 mod 8 up to LIMIT (these split in Z[sqrt(-2)])
    print("Finding primes p = 1 mod 8 with norm representations ...")
    primes_1mod8 = []
    angles = []
    reps = []

    for p in range(17, LIMIT, 8):  # p = 1 mod 8
        if not is_prime[p]:
            continue
        rep = find_norm_rep(p)
        if rep:
            c, d = rep
            theta = np.arctan2(d * np.sqrt(2), c)
            primes_1mod8.append(p)
            angles.append(theta)
            reps.append(rep)

    n_total = len(primes_1mod8)
    primes_arr = np.array(primes_1mod8, dtype=np.int64)
    angles_arr = np.array(angles)
    print(f"  {n_total:,} primes p = 1 mod 8 with representations")

    # ================================================================
    # TEST 1: Do twin primes have a different angle distribution?
    # ================================================================
    print("\n--- TEST 1: Twin vs non-twin angle distributions ---")

    is_twin = np.array([is_prime[p + 2] for p in primes_1mod8], dtype=bool)
    n_twin = is_twin.sum()
    n_nontwin = n_total - n_twin

    print(f"  Twins: {n_twin:,}, Non-twins: {n_nontwin:,}")

    twin_angles = angles_arr[is_twin]
    nontwin_angles = angles_arr[~is_twin]

    # Compare distributions
    twin_mean = twin_angles.mean()
    nontwin_mean = nontwin_angles.mean()
    overall_mean = angles_arr.mean()

    print(f"  Mean angle (twin):     {twin_mean:.6f}")
    print(f"  Mean angle (non-twin): {nontwin_mean:.6f}")
    print(f"  Mean angle (all):      {overall_mean:.6f}")
    print(f"  Difference:            {twin_mean - nontwin_mean:+.6f}")

    # KS test between twin and non-twin distributions
    sorted_twin = np.sort(twin_angles)
    sorted_nontwin = np.sort(nontwin_angles)

    # Two-sample KS
    all_sorted = np.sort(np.concatenate([twin_angles, nontwin_angles]))
    ecdf_twin = np.searchsorted(sorted_twin, all_sorted, side="right") / n_twin
    ecdf_nontwin = np.searchsorted(sorted_nontwin, all_sorted, side="right") / n_nontwin
    ks_2sample = np.max(np.abs(ecdf_twin - ecdf_nontwin))
    ks_crit = 1.36 * np.sqrt((n_twin + n_nontwin) / (n_twin * n_nontwin))

    print(f"  Two-sample KS: {ks_2sample:.6f} (crit = {ks_crit:.6f})")
    if ks_2sample > ks_crit:
        print(f"  -> DISTRIBUTIONS ARE DIFFERENT! Hecke character separates twins.")
    else:
        print(f"  -> Distributions are the same. Hecke character does NOT separate.")

    # ================================================================
    # TEST 2 (ADVERSARIAL): Is the 0.81 correlation just a proximity effect?
    # ================================================================
    print("\n--- TEST 2: Proximity control (k=2 vs k=4,6,8,10) ---")

    print(f"  For each gap k, compute mean Re(chi(pi_p) * conj(chi(pi_{'{p+k}'})))")
    print(f"  If k=2 is special, its correlation should be different from k=4,6,...")

    results = {}
    for k in [2, 4, 6, 8, 10, 12, 20, 30, 50, 100]:
        corr_sum = 0.0
        count = 0
        for i, p in enumerate(primes_1mod8):
            pk = p + k
            if pk >= LIMIT + 300:
                break
            if not is_prime[pk]:
                continue
            # Check if p+k = 1 or 3 mod 8 (representable as norm)
            if pk % 8 not in (1, 3):
                continue
            rep_k = find_norm_rep(pk)
            if rep_k is None:
                continue

            c1, d1 = reps[i]
            c2, d2 = rep_k
            sp1 = np.sqrt(p)
            sp2 = np.sqrt(pk)
            # Re(chi(pi1) * conj(chi(pi2)))
            corr = (c1*c2 + 2*d1*d2) / (sp1 * sp2)
            corr_sum += corr
            count += 1

        if count > 0:
            mean_corr = corr_sum / count
            results[k] = (mean_corr, count)
            marker = " <-- TWIN GAP" if k == 2 else ""
            print(f"  k={k:>3}: mean corr = {mean_corr:.6f}, "
                  f"n={count:,}{marker}")

    # ================================================================
    # TEST 3: Is the correlation explained by the singular series?
    # ================================================================
    print("\n--- TEST 3: Singular series control ---")

    # The singular series S(k) for gap k predicts the DENSITY of pairs
    # but not the ANGULAR correlation. If the angular correlation is
    # just tracking the density, it would scale with S(k).
    # If it's independent of S(k), it's genuine angular structure.

    C2 = 0.66016235
    print(f"  {'k':>4} {'corr':>10} {'S(k)':>10} {'corr/S(k)':>10} {'n_pairs':>8}")
    for k in sorted(results.keys()):
        corr, cnt = results[k]
        # Simplified singular series
        Sk = 2 * C2
        # Correction for odd prime factors of k
        temp_k = k
        for p in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
            if temp_k % p == 0:
                Sk *= (p - 1) / (p - 2)
                while temp_k % p == 0:
                    temp_k //= p
        ratio = corr / Sk if Sk > 0 else 0
        print(f"  {k:>4} {corr:>10.6f} {Sk:>10.4f} {ratio:>10.6f} {cnt:>8,}")

    # ================================================================
    # VERDICT
    # ================================================================
    print("\n" + "=" * 60)
    print("VERDICT")
    print("=" * 60)

    twin_corr = results.get(2, (0, 0))[0]
    other_corrs = [results[k][0] for k in results if k != 2 and k <= 12]
    if other_corrs:
        avg_other = np.mean(other_corrs)
        print(f"""
  Twin (k=2) correlation:     {twin_corr:.6f}
  Average other (k=4..12):    {avg_other:.6f}
  Ratio twin/other:           {twin_corr/max(avg_other, 0.001):.4f}
""")
        if abs(twin_corr - avg_other) / max(avg_other, 0.001) < 0.1:
            print("  ADVERSARIAL FINDING: The k=2 correlation is NOT special.")
            print("  It's approximately the same as other small gaps.")
            print("  The 0.81 is a PROXIMITY EFFECT, not twin-specific structure.")
            print("  The Hecke approach does NOT provide a new handle.")
        else:
            print("  The k=2 correlation IS different from other gaps.")
            print("  The Hecke character carries twin-specific information.")
            print("  The approach has genuine potential.")

    # ================================================================
    # Plot
    # ================================================================
    print("\nPlotting ...")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    # (a) Twin vs non-twin angle distributions
    ax = axes[0]
    bins = np.linspace(0, np.pi/2, 100)
    ax.hist(twin_angles, bins=bins, density=True, alpha=0.6,
            color="blue", label=f"Twin (n={n_twin:,})")
    ax.hist(nontwin_angles, bins=bins, density=True, alpha=0.6,
            color="gray", label=f"Non-twin (n={n_nontwin:,})")
    ax.set_xlabel("Angle theta")
    ax.set_ylabel("Density")
    ax.set_title("Angle distribution: twin vs non-twin")
    ax.legend(fontsize=8)

    # (b) Correlation vs gap k
    ax = axes[1]
    ks = sorted(results.keys())
    corrs = [results[k][0] for k in ks]
    ax.plot(ks, corrs, "bo-", ms=6)
    ax.axhline(0, color="gray", ls="--", lw=0.5)
    ax.set_xlabel("Gap k")
    ax.set_ylabel("Mean Re(chi correlation)")
    ax.set_title("Hecke correlation vs gap size")
    # Highlight k=2
    if 2 in results:
        ax.plot(2, results[2][0], "ro", ms=10, label="k=2 (twins)")
        ax.legend()

    # (c) Correlation vs 1/k (should decay?)
    ax = axes[2]
    inv_k = [1/k for k in ks if k > 0]
    ax.plot(inv_k, corrs, "bo-", ms=6)
    ax.set_xlabel("1/k")
    ax.set_ylabel("Mean Re(chi correlation)")
    ax.set_title("Correlation vs 1/gap")

    fig.tight_layout()
    fig.savefig(OUTPUT / "hecke_separation.png", dpi=150)
    print(f"  saved output/hecke_separation.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
