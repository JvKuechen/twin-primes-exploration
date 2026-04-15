"""
Task 12: Sweet-spot restricted level of distribution.

Restrict F-I primes to the best congruence classes (mod 30) that
amplify the twin rate by 1.49x. Recompute the equidistribution
quality. Does restricting to the sweet spot improve the effective
level of distribution?

If yes: the restriction tightens the error terms and might push
theta past 1/2 without new exponential sum estimates.

If no: the restriction helps the main term but not the error,
so it doesn't change the proof difficulty.

Also compare: ALL F-I primes vs sweet-spot-only vs cold-spot-only.
If the cold spots have WORSE equidistribution, that means the
sweet spots are filtering out noise.

Output:
  output/sweetspot_lod.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from math import gcd

OUTPUT = Path("output")


def sieve_small(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    for i in range(2, int(limit**0.5) + 1):
        if ip[i]:
            ip[i*i::i] = False
    return np.nonzero(ip)[0]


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


def compute_bv_quality(primes, prime_moduli, label):
    """Compute chi-squared equidistribution quality for a set of primes."""
    n_p = len(primes)
    n_mod = len(prime_moduli)
    chi2_norm = np.zeros(n_mod)
    bv_disc = np.zeros(n_mod)

    for idx, q in enumerate(prime_moduli):
        q = int(q)
        phi_q = euler_phi(q)

        res = (primes % q).astype(np.int32)
        obs = np.bincount(res, minlength=q).astype(np.float64)

        coprime = np.array([gcd(r, q) == 1 for r in range(q)])
        exp = np.zeros(q)
        exp[coprime] = n_p / phi_q

        # chi-squared
        mask = coprime & (exp > 0)
        if mask.sum() > 0:
            chi2 = float(np.sum((obs[mask] - exp[mask])**2 / exp[mask]))
            chi2_norm[idx] = chi2 / max(phi_q - 1, 1)

        # max discrepancy
        disc = np.abs(obs - exp)
        disc[~coprime] = 0
        bv_disc[idx] = disc.max()

    bv_cumsum = np.cumsum(bv_disc)
    return chi2_norm, bv_disc, bv_cumsum


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Load data
    print("Loading F-I data ...")
    data = np.load(OUTPUT / "fi_deep_data.npz")
    primes = data["primes"]
    a_vals = data["a_vals"]
    b_vals = data["b_vals"]
    is_twin = data["is_twin"]
    n_fi = len(primes)
    N = int(primes[-1])

    # Identify sweet spots and cold spots (mod 30)
    a30 = a_vals % 30
    b30 = b_vals % 30

    # Compute twin rate per class
    base_rate = is_twin.sum() / n_fi
    print(f"Baseline twin rate: {100*base_rate:.2f}%")

    # Sweet spot: classes with twin rate > 1.3x baseline
    # Cold spot: classes with twin rate < 0.7x baseline or == 0
    sweet_mask = np.zeros(n_fi, dtype=np.bool_)
    cold_mask = np.zeros(n_fi, dtype=np.bool_)
    mid_mask = np.zeros(n_fi, dtype=np.bool_)

    n_sweet_classes = 0
    n_cold_classes = 0

    for ra in range(30):
        for rb in range(30):
            cls = (a30 == ra) & (b30 == rb)
            nc = int(cls.sum())
            if nc < 50:
                continue
            nt = int((cls & is_twin).sum())
            rate = nt / nc
            ratio = rate / base_rate

            if ratio > 1.3:
                sweet_mask |= cls
                n_sweet_classes += 1
            elif ratio < 0.5 or nt == 0:
                cold_mask |= cls
                n_cold_classes += 1
            else:
                mid_mask |= cls

    sweet_primes = primes[sweet_mask]
    cold_primes = primes[cold_mask]
    mid_primes = primes[mid_mask]

    n_sweet = len(sweet_primes)
    n_cold = len(cold_primes)
    n_mid = len(mid_primes)

    sweet_twin_rate = is_twin[sweet_mask].mean() if n_sweet > 0 else 0
    cold_twin_rate = is_twin[cold_mask].mean() if n_cold > 0 else 0

    print(f"\nSweet spot ({n_sweet_classes} classes): {n_sweet:,} primes, "
          f"twin rate {100*sweet_twin_rate:.2f}%")
    print(f"Cold spot  ({n_cold_classes} classes): {n_cold:,} primes, "
          f"twin rate {100*cold_twin_rate:.2f}%")
    print(f"Middle     : {n_mid:,} primes")

    # Generate prime moduli
    Q_max = min(30000, int(N**0.45))
    prime_moduli = sieve_small(Q_max + 1)
    # Exclude primes that divide 30 (since our classes are mod 30)
    prime_moduli = prime_moduli[(prime_moduli >= 7)]
    n_moduli = len(prime_moduli)
    print(f"\nTesting {n_moduli} prime moduli up to {prime_moduli[-1]:,}")

    # Compute BV quality for each subset
    print("\nComputing equidistribution for ALL F-I primes ...")
    chi2_all, disc_all, bv_all = compute_bv_quality(
        primes, prime_moduli, "all")

    print("Computing equidistribution for SWEET SPOT primes ...")
    chi2_sweet, disc_sweet, bv_sweet = compute_bv_quality(
        sweet_primes, prime_moduli, "sweet")

    print("Computing equidistribution for COLD SPOT primes ...")
    chi2_cold, disc_cold, bv_cold = compute_bv_quality(
        cold_primes, prime_moduli, "cold")

    t1 = perf_counter()
    print(f"  ({t1-t0:.1f}s)")

    # Compute theta values
    logN = np.log(N)
    theta_arr = np.log(prime_moduli.astype(float)) / logN

    # Normalized BV sums (by respective pi / (log N)^2)
    ref_all = n_fi / logN**2
    ref_sweet = n_sweet / logN**2
    ref_cold = n_cold / logN**2

    bv_norm_all = bv_all / ref_all
    bv_norm_sweet = bv_sweet / max(ref_sweet, 1)
    bv_norm_cold = bv_cold / max(ref_cold, 1)

    # --- Results ---
    print("\n" + "=" * 65)
    print("RESULTS")
    print("=" * 65)

    # Chi-squared quality by range
    print("\nMean normalized chi-squared by modulus range:")
    print(f"{'q range':>15} {'All':>8} {'Sweet':>8} {'Cold':>8}")
    for lo, hi in [(7, 50), (50, 200), (200, 1000), (1000, 5000),
                   (5000, 15000), (15000, Q_max+1)]:
        mask = (prime_moduli >= lo) & (prime_moduli < hi)
        if mask.sum() > 0:
            print(f"  {lo:>5}-{hi:>5}  "
                  f"{chi2_all[mask].mean():>8.3f} "
                  f"{chi2_sweet[mask].mean():>8.3f} "
                  f"{chi2_cold[mask].mean():>8.3f}")

    # Theta estimates
    print(f"\nNormalized BV sum at max Q (theta={theta_arr[-1]:.3f}):")
    print(f"  All:   {bv_norm_all[-1]:.1f}x threshold")
    print(f"  Sweet: {bv_norm_sweet[-1]:.1f}x threshold")
    print(f"  Cold:  {bv_norm_cold[-1]:.1f}x threshold")

    # The key comparison: does sweet spot have better chi2?
    # Use only large q where local density correction is minimal
    large_q_mask = prime_moduli > 5000
    if large_q_mask.sum() > 0:
        chi2_all_large = chi2_all[large_q_mask].mean()
        chi2_sweet_large = chi2_sweet[large_q_mask].mean()
        chi2_cold_large = chi2_cold[large_q_mask].mean()
        improvement = (chi2_all_large - chi2_sweet_large) / chi2_all_large

        print(f"\nChi2 quality at large q (>{5000}):")
        print(f"  All F-I primes:    {chi2_all_large:.4f}")
        print(f"  Sweet spot only:   {chi2_sweet_large:.4f}")
        print(f"  Cold spot only:    {chi2_cold_large:.4f}")
        print(f"  Sweet improvement: {100*improvement:+.1f}%")

        if chi2_sweet_large < chi2_all_large:
            print("  --> Sweet spot HAS better equidistribution")
        else:
            print("  --> Sweet spot does NOT improve equidistribution")

    print("=" * 65)

    # --- Plots ---
    print("\nPlotting ...")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) Chi2 quality comparison (running mean)
    ax = axes[0, 0]
    win = max(1, n_moduli // 50)
    for arr, label, color in [(chi2_all, "All", "blue"),
                               (chi2_sweet, "Sweet spot", "green"),
                               (chi2_cold, "Cold spot", "red")]:
        sm = np.convolve(arr, np.ones(win)/win, mode="valid")
        sx = prime_moduli[win//2:win//2+len(sm)]
        ax.plot(sx, sm, color=color, lw=1.2, label=label, alpha=0.8)
    ax.axhline(1.0, color="black", ls="--", lw=0.5, label="Expected (1.0)")
    ax.set_xscale("log")
    ax.set_xlabel("Modulus q")
    ax.set_ylabel("Normalized chi2")
    ax.set_title("Equidistribution quality by subset")
    ax.legend(fontsize=8)
    ax.set_ylim(0, 5)

    # (b) Normalized BV sum vs theta
    ax = axes[0, 1]
    step = max(1, n_moduli // 3000)
    ax.plot(theta_arr[::step], bv_norm_all[::step], "b-", lw=0.8,
            label="All", alpha=0.7)
    ax.plot(theta_arr[::step], bv_norm_sweet[::step], "g-", lw=0.8,
            label="Sweet", alpha=0.7)
    ax.plot(theta_arr[::step], bv_norm_cold[::step], "r-", lw=0.8,
            label="Cold", alpha=0.7)
    ax.axhline(1.0, color="black", ls="--", lw=1, label="Threshold")
    ax.axvline(0.5, color="black", ls=":", lw=1, alpha=0.5)
    ax.set_xlabel("theta = log(Q) / log(N)")
    ax.set_ylabel("E(Q) / [pi / (ln N)^2]")
    ax.set_title("Normalized BV sum")
    ax.legend(fontsize=8)
    ax.set_ylim(0, min(200, max(bv_norm_all[-1], bv_norm_sweet[-1]) * 1.1))

    # (c) Per-modulus chi2 scatter (sweet vs all)
    ax = axes[1, 0]
    ax.scatter(chi2_all, chi2_sweet, s=3, alpha=0.3, c="steelblue")
    lim = max(chi2_all.max(), chi2_sweet.max()) * 1.05
    ax.plot([0, lim], [0, lim], "r--", lw=1, label="y=x")
    ax.set_xlabel("Chi2 (all F-I primes)")
    ax.set_ylabel("Chi2 (sweet spot only)")
    ax.set_title("Per-modulus chi2: sweet vs all")
    ax.legend(fontsize=8)
    ax.set_xlim(0, min(lim, 20))
    ax.set_ylim(0, min(lim, 20))

    # (d) Ratio of BV sums (sweet/all)
    ax = axes[1, 1]
    # Avoid division by zero
    ratio_bv = np.where(bv_all > 0, bv_sweet / bv_all, 1.0)
    win2 = max(1, n_moduli // 30)
    sm_ratio = np.convolve(ratio_bv, np.ones(win2)/win2, mode="valid")
    sx = theta_arr[win2//2:win2//2+len(sm_ratio)]
    ax.plot(sx, sm_ratio, "g-", lw=1.5)
    ax.axhline(n_sweet / n_fi, color="red", ls="--", lw=1,
               label=f"Size ratio ({n_sweet/n_fi:.3f})")
    ax.set_xlabel("theta = log(Q) / log(N)")
    ax.set_ylabel("BV(sweet) / BV(all)")
    ax.set_title("Sweet-spot BV ratio vs size ratio")
    ax.legend(fontsize=8)
    ax.set_ylim(0, 1)

    fig.tight_layout()
    fig.savefig(OUTPUT / "sweetspot_lod.png", dpi=150)
    print(f"  saved output/sweetspot_lod.png")

    plt.close("all")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
