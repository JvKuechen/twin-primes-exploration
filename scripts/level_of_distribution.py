"""
Task 9: Empirical level of distribution for F-I primes.

The Bombieri-Vinogradov theorem says primes are equidistributed in
arithmetic progressions mod q, for "most" q up to Q = N^{1/2-eps}.

We measure the ACTUAL equidistribution quality for F-I primes:
  E(Q) = sum_{q <= Q, q prime} max_{gcd(a,q)=1}
         |pi_FI(N;q,a) - expected(q,a)|

If E(Q) << pi_FI(N) / (log N)^2 up to Q = N^theta, then theta is
the empirical level of distribution.  We need theta > 1/2.

Output:
  output/level_of_dist.png      -- BV sum vs Q and quality metrics
  output/level_of_dist_data.npz -- raw data
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from math import gcd

OUTPUT = Path("output")


def sieve_small(limit):
    """Small sieve for generating prime moduli."""
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    for i in range(2, int(limit**0.5) + 1):
        if ip[i]:
            ip[i*i::i] = False
    return np.nonzero(ip)[0]


def local_density(q):
    """For prime q, compute #{(a,b) mod q : a^2+b^4 = r mod q} for each r.
    Returns array of length q."""
    a = np.arange(q, dtype=np.int64)
    b = np.arange(q, dtype=np.int64)
    A, B = np.meshgrid(a, b)
    V = (A * A + B * B * B * B) % q   # a^2 + b^4 mod q
    counts = np.bincount(V.ravel(), minlength=q)
    return counts.astype(np.float64)


def euler_phi(n):
    """Euler's totient."""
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


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Load F-I primes
    print("Loading F-I prime data ...")
    data = np.load(OUTPUT / "fi_deep_data.npz")
    primes = data["primes"]       # sorted F-I primes up to 10^10
    is_twin = data["is_twin"]
    n_fi = len(primes)
    N = int(primes[-1])

    # Also separate twin F-I primes
    twin_primes = primes[is_twin]
    n_twin = len(twin_primes)

    print(f"  F-I primes: {n_fi:,} up to {N:,}")
    print(f"  F-I twins:  {n_twin:,}")
    print(f"  N^(1/2) = {int(N**0.5):,}")
    print(f"  N^(1/4) = {int(N**0.25):,}")

    # Generate prime moduli up to Q_max
    # We'll check q up to N^{0.45} to see if we approach theta=1/2
    Q_max = min(50000, int(N**0.45))
    prime_moduli = sieve_small(Q_max + 1)
    prime_moduli = prime_moduli[prime_moduli >= 3]  # skip q=2
    n_moduli = len(prime_moduli)
    print(f"\nChecking {n_moduli} prime moduli up to {Q_max:,}")
    print(f"  (N^0.45 = {int(N**0.45):,}, N^0.50 = {int(N**0.50):,})")

    # For each q: compute max discrepancy and chi-squared
    bv_discrepancy = np.zeros(n_moduli)
    chi2_values = np.zeros(n_moduli)
    bv_discrepancy_twin = np.zeros(n_moduli)

    # Precompute local densities for small q (exact), skip for large q
    LOCAL_EXACT_LIMIT = 500

    print("\nComputing equidistribution quality ...")
    for idx, q in enumerate(prime_moduli):
        q = int(q)
        phi_q = euler_phi(q)

        # Observed counts per residue class
        res = (primes % q).astype(np.int32)
        obs = np.bincount(res, minlength=q).astype(np.float64)

        # Expected counts
        if q <= LOCAL_EXACT_LIMIT:
            # Exact local density
            ld = local_density(q)
            # Only coprime classes matter (primes can't be in class 0 mod q, except q itself)
            coprime = np.array([gcd(r, q) == 1 for r in range(q)])
            # Expected: proportional to local density among coprime classes
            ld_coprime = ld.copy()
            ld_coprime[~coprime] = 0
            total_ld = ld_coprime.sum()
            if total_ld > 0:
                exp = n_fi * ld_coprime / total_ld
            else:
                exp = np.full(q, n_fi / phi_q)
                exp[~coprime] = 0
        else:
            # Approximate: uniform among coprime classes
            coprime = np.array([gcd(r, q) == 1 for r in range(q)])
            exp = np.zeros(q)
            exp[coprime] = n_fi / phi_q

        # Max discrepancy (BV-style)
        disc = np.abs(obs - exp)
        disc[~coprime] = 0
        bv_discrepancy[idx] = disc.max()

        # Chi-squared
        mask = coprime & (exp > 0)
        if mask.sum() > 0:
            chi2 = np.sum((obs[mask] - exp[mask])**2 / exp[mask])
            chi2_values[idx] = chi2
        else:
            chi2_values[idx] = 0

        # Same for twin primes
        res_t = (twin_primes % q).astype(np.int32)
        obs_t = np.bincount(res_t, minlength=q).astype(np.float64)
        exp_t = np.zeros(q)
        exp_t[coprime] = n_twin / phi_q
        disc_t = np.abs(obs_t - exp_t)
        disc_t[~coprime] = 0
        bv_discrepancy_twin[idx] = disc_t.max()

        if (idx + 1) % 1000 == 0:
            print(f"  {idx+1}/{n_moduli}  ({perf_counter()-t0:.1f}s)")

    t1 = perf_counter()
    print(f"  done ({t1-t0:.1f}s)")

    # Cumulative BV sum
    bv_cumsum = np.cumsum(bv_discrepancy)
    bv_cumsum_twin = np.cumsum(bv_discrepancy_twin)

    # Reference: pi_FI / (log N)^A for A=2,3
    logN = np.log(N)
    ref_A2 = n_fi / logN**2
    ref_A3 = n_fi / logN**3

    # Find empirical level of distribution
    # theta such that BV_cumsum(N^theta) ~ ref_A2
    log_q = np.log(prime_moduli.astype(float))
    theta_arr = log_q / np.log(N)

    # Where does BV sum exceed reference?
    exceeded_A2 = bv_cumsum > ref_A2
    exceeded_A3 = bv_cumsum > ref_A3
    if exceeded_A2.any():
        theta_A2 = theta_arr[np.argmax(exceeded_A2)]
    else:
        theta_A2 = theta_arr[-1]
    if exceeded_A3.any():
        theta_A3 = theta_arr[np.argmax(exceeded_A3)]
    else:
        theta_A3 = theta_arr[-1]

    # Chi-squared quality: expected value is phi(q)-1
    # Normalized: chi2 / (phi(q)-1) should be ~1 for good equidistribution
    expected_chi2 = np.array([euler_phi(int(q)) - 1 for q in prime_moduli],
                             dtype=np.float64)
    chi2_normalized = chi2_values / np.maximum(expected_chi2, 1)

    # --- Results ---
    print("\n" + "=" * 60)
    print("RESULTS")
    print("=" * 60)
    print(f"N = {N:,}")
    print(f"pi_FI(N) = {n_fi:,}")
    print(f"pi_FI(N) / (log N)^2 = {ref_A2:,.0f}")
    print(f"pi_FI(N) / (log N)^3 = {ref_A3:,.0f}")
    print(f"Moduli checked: up to {prime_moduli[-1]:,} "
          f"(theta = {theta_arr[-1]:.4f})")
    print(f"\nBV sum at max Q: {bv_cumsum[-1]:,.0f}")
    print(f"  vs ref A=2:    {ref_A2:,.0f}")
    print(f"  vs ref A=3:    {ref_A3:,.0f}")
    print(f"\nEmpirical level of distribution:")
    print(f"  theta (A=2 ref): >= {theta_A2:.4f}")
    print(f"  theta (A=3 ref): >= {theta_A3:.4f}")
    print(f"  Need: theta > 0.5000")

    # Chi-squared summary
    print(f"\nChi-squared quality (should be ~1.0):")
    for qcut in [10, 50, 100, 500, 1000, 5000, 10000, Q_max]:
        mask = prime_moduli <= qcut
        if mask.any():
            mn = chi2_normalized[mask].mean()
            print(f"  q <= {qcut:>6}: mean normalized chi2 = {mn:.4f}")

    # Spot-check specific moduli
    print(f"\nSpot checks (selected moduli):")
    print(f"  {'q':>6} {'max_disc':>10} {'chi2':>10} {'expected':>10} "
          f"{'chi2/exp':>10} {'theta':>7}")
    for q_check in [3, 5, 7, 11, 29, 97, 499, 997, 4999, 9973,
                    prime_moduli[-1]]:
        mask = prime_moduli == q_check
        if mask.any():
            i = np.argmax(mask)
            print(f"  {int(prime_moduli[i]):>6} "
                  f"{bv_discrepancy[i]:>10.0f} "
                  f"{chi2_values[i]:>10.1f} "
                  f"{expected_chi2[i]:>10.0f} "
                  f"{chi2_normalized[i]:>10.4f} "
                  f"{theta_arr[i]:>7.4f}")

    print("=" * 60)

    # --- Plots ---
    print("\nPlotting ...")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) Cumulative BV sum vs Q
    ax = axes[0, 0]
    ax.plot(prime_moduli, bv_cumsum, "b-", lw=0.5, alpha=0.7,
            label="F-I primes")
    ax.plot(prime_moduli, bv_cumsum_twin, "r-", lw=0.5, alpha=0.7,
            label="F-I twins")
    ax.axhline(ref_A2, color="green", ls="--", lw=1.5,
               label=f"pi_FI / (ln N)^2 = {ref_A2:,.0f}")
    ax.axhline(ref_A3, color="orange", ls="--", lw=1.5,
               label=f"pi_FI / (ln N)^3 = {ref_A3:,.0f}")
    ax.axvline(N**0.5, color="red", ls=":", lw=1, alpha=0.5,
               label=f"N^(1/2) = {int(N**0.5):,}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Q (max modulus)")
    ax.set_ylabel("Cumulative BV sum")
    ax.set_title("Bombieri-Vinogradov sum E(Q)")
    ax.legend(fontsize=7)

    # (b) BV sum vs theta
    ax = axes[0, 1]
    ax.plot(theta_arr, bv_cumsum / ref_A2, "b-", lw=0.5)
    ax.axhline(1.0, color="red", ls="--", lw=1.5, label="Threshold")
    ax.axvline(0.5, color="red", ls=":", lw=1, alpha=0.5, label="theta = 1/2")
    ax.set_xlabel("theta = log(Q) / log(N)")
    ax.set_ylabel("E(Q) / [pi_FI / (ln N)^2]")
    ax.set_title("Normalized BV sum vs level")
    ax.legend(fontsize=8)
    ax.set_ylim(0, min(5, (bv_cumsum / ref_A2).max() * 1.1))

    # (c) Normalized chi-squared vs q
    ax = axes[1, 0]
    ax.scatter(prime_moduli, chi2_normalized, s=1, alpha=0.3, c="steelblue")
    # running average
    win = max(1, n_moduli // 50)
    if win > 1:
        smooth = np.convolve(chi2_normalized, np.ones(win)/win, mode="valid")
        sx = prime_moduli[win//2:win//2+len(smooth)]
        ax.plot(sx, smooth, "r-", lw=1.5, label="Running mean")
    ax.axhline(1.0, color="green", ls="--", lw=1, label="Expected (1.0)")
    ax.set_xscale("log")
    ax.set_xlabel("Modulus q")
    ax.set_ylabel("chi2 / (phi(q)-1)")
    ax.set_title("Equidistribution quality per modulus")
    ax.legend(fontsize=8)
    ax.set_ylim(0, 3)

    # (d) Per-modulus max discrepancy
    ax = axes[1, 1]
    expected_disc = np.sqrt(n_fi / prime_moduli.astype(float))  # sqrt(N/q) scaling
    ax.scatter(prime_moduli, bv_discrepancy, s=1, alpha=0.3, c="steelblue",
               label="Observed")
    ax.plot(prime_moduli, expected_disc, "r-", lw=1, alpha=0.7,
            label="sqrt(pi_FI / q)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Modulus q")
    ax.set_ylabel("Max discrepancy")
    ax.set_title("Per-modulus max discrepancy")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "level_of_dist.png", dpi=150)
    print(f"  saved output/level_of_dist.png")

    plt.close("all")

    np.savez(OUTPUT / "level_of_dist_data.npz",
             prime_moduli=prime_moduli,
             bv_discrepancy=bv_discrepancy,
             bv_cumsum=bv_cumsum,
             chi2_values=chi2_values,
             chi2_normalized=chi2_normalized,
             bv_cumsum_twin=bv_cumsum_twin,
             theta_arr=theta_arr)
    print(f"  saved output/level_of_dist_data.npz")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
