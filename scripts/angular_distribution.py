"""
Task 1: Angular distribution of twin-producing Gaussian primes.

For every twin prime pair (p, p+2) with p < LIMIT, exactly one member
is 1 (mod 4) and splits in Z[i] as a^2 + b^2.  We compute the angle
theta = arctan(b/a) (with a >= b > 0, so theta in (0, pi/4)) and test
whether these angles are equidistributed or clustered.

Equidistributed = expected (Hecke theorem applies generically).
Clustered = novel finding -- points at specific automorphic forms.

Output:
  output/angular_distribution.png   -- 4-panel overview
  output/angular_deviation.png      -- fine-grained deviation analysis
  output/angular_data.npz           -- raw data for downstream tasks
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

LIMIT = 10**8
OUTPUT = Path("output")


# -- Sieve -------------------------------------------------------------------

def sieve_primes(limit):
    """Sieve of Eratosthenes.  Returns bool array is_prime[0..limit-1]."""
    is_prime = np.ones(limit, dtype=np.bool_)
    is_prime[0] = is_prime[1] = False
    is_prime[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if is_prime[i]:
            is_prime[i * i :: 2 * i] = False
    return is_prime


# -- Cornacchia (sum of two squares) -----------------------------------------

def _sqrt_neg1_mod(p):
    """Find r with r^2 = -1 (mod p) for prime p = 1 (mod 4).  r <= p//2."""
    pm = gmpy2.mpz(p)
    exp = gmpy2.mpz((p - 1) // 4)
    for a in (2, 3, 5, 6, 7, 8, 10, 11, 12, 13, 14, 15, 17, 19, 20,
              21, 23, 24, 26, 27, 28, 29, 31, 37, 41, 43):
        r = int(gmpy2.powmod(gmpy2.mpz(a), exp, pm))
        if (r * r) % p == p - 1:
            return r if r <= p // 2 else p - r
    # fallback -- extremely unlikely to reach here
    for a in range(44, 10000):
        r = int(gmpy2.powmod(gmpy2.mpz(a), exp, pm))
        if (r * r) % p == p - 1:
            return r if r <= p // 2 else p - r
    raise RuntimeError(f"sqrt(-1) mod {p} not found")


def cornacchia(p):
    """Return (a, b) with a >= b > 0 and a^2 + b^2 = p (p prime, 1 mod 4)."""
    r = _sqrt_neg1_mod(p)
    # Euclidean descent
    a0, a1 = p, r
    bound = int(gmpy2.isqrt(p))
    while a1 > bound:
        a0, a1 = a1, a0 % a1
    s = a1
    t = int(gmpy2.isqrt(p - s * s))
    # verify (guards against isqrt rounding)
    if s * s + t * t != p:
        for delta in (-1, 1, -2, 2):
            tc = t + delta
            if tc > 0 and s * s + tc * tc == p:
                t = tc
                break
        else:
            raise RuntimeError(f"Cornacchia failed: p={p}, s={s}, t={t}")
    return (s, t) if s >= t else (t, s)


# -- Main --------------------------------------------------------------------

def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # 1. Sieve
    print(f"Sieving primes up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 3)        # +3 so p+2 is always in range
    t_sieve = perf_counter()
    print(f"  done in {t_sieve - t0:.1f}s")

    # 2. Twin pairs via numpy
    print("Finding twin prime pairs ...")
    # twin_mask[i] == True  <=>  i and i+2 are both prime
    twin_mask = is_prime[:-2] & is_prime[2:]
    twins_p = np.nonzero(twin_mask)[0]
    twins_p = twins_p[twins_p >= 3]            # skip degenerate (1,3)
    n_twins = len(twins_p)
    t_twins = perf_counter()
    print(f"  {n_twins:,} pairs in {t_twins - t_sieve:.1f}s")

    del is_prime, twin_mask                    # free ~200 MB

    # 3. Gaussian decomposition + angles
    print("Computing Gaussian decompositions ...")
    angles = np.empty(n_twins, dtype=np.float64)
    a_vals = np.empty(n_twins, dtype=np.int64)
    b_vals = np.empty(n_twins, dtype=np.int64)
    split_primes = np.empty(n_twins, dtype=np.int64)
    which_member = np.empty(n_twins, dtype=np.int8)  # 0 = lower, 1 = upper

    for i, p in enumerate(twins_p):
        p = int(p)
        if p % 4 == 1:
            sp = p
            which_member[i] = 0
        else:
            sp = p + 2
            which_member[i] = 1
        a, b = cornacchia(sp)
        a_vals[i] = a
        b_vals[i] = b
        split_primes[i] = sp
        angles[i] = np.arctan2(b, a)

        if (i + 1) % 100000 == 0:
            el = perf_counter() - t_twins
            print(f"  {i+1:,}/{n_twins:,}  ({el:.1f}s)")

    t_dec = perf_counter()
    print(f"  done in {t_dec - t_twins:.1f}s")

    # 4. Statistics
    pi4 = np.pi / 4.0
    pi8 = np.pi / 8.0
    uniform_std = pi4 / np.sqrt(12.0)

    mean_a = angles.mean()
    std_a = angles.std()

    print()
    print("=" * 60)
    print("RESULTS")
    print("=" * 60)
    print(f"Twin pairs analysed : {n_twins:,}")
    print(f"Angle range         : [{angles.min():.6f}, {angles.max():.6f}]")
    print(f"Theoretical range   : (0, {pi4:.6f})")
    print(f"Mean   observed     : {mean_a:.6f}   expected {pi8:.6f}   "
          f"diff {mean_a - pi8:+.6f}")
    print(f"StdDev observed     : {std_a:.6f}   expected {uniform_std:.6f}   "
          f"diff {std_a - uniform_std:+.6f}")

    # Chi-squared (100 bins)
    n_bins = 100
    counts, edges = np.histogram(angles, bins=n_bins, range=(0, pi4))
    expected = n_twins / n_bins
    chi2 = float(np.sum((counts - expected) ** 2 / expected))
    df = n_bins - 1
    chi2_sigma = (chi2 - df) / np.sqrt(2.0 * df)
    print(f"\nChi-squared ({n_bins} bins) : {chi2:.2f}  "
          f"(df={df}, {chi2_sigma:+.1f} sigma from expected)")

    # KS test
    sorted_a = np.sort(angles)
    ecdf = np.arange(1, n_twins + 1) / n_twins
    tcdf = sorted_a / pi4
    ks = float(np.max(np.abs(ecdf - tcdf)))
    ks_crit = 1.36 / np.sqrt(n_twins)
    ks_verdict = "REJECT uniformity" if ks > ks_crit else "consistent with uniform"
    print(f"KS statistic        : {ks:.6f}  "
          f"(crit @5%% = {ks_crit:.6f})  -> {ks_verdict}")

    # Which member splits more often?
    n_lower = int(np.sum(which_member == 0))
    n_upper = n_twins - n_lower
    print(f"\nSplit member is lower twin: {n_lower:,} ({100*n_lower/n_twins:.1f}%%)")
    print(f"Split member is upper twin: {n_upper:,} ({100*n_upper/n_twins:.1f}%%)")
    print("=" * 60)

    # 5. Plots
    print("\nGenerating plots ...")
    centers = (edges[:-1] + edges[1:]) / 2
    z_scores = (counts - expected) / np.sqrt(expected)

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) Histogram
    ax = axes[0, 0]
    ax.hist(angles, bins=200, density=True, alpha=0.7,
            color="steelblue", edgecolor="none")
    ax.axhline(y=1.0 / pi4, color="red", ls="--", lw=1.5,
               label="Uniform density")
    ax.set_xlabel("theta = arctan(b/a)")
    ax.set_ylabel("Density")
    ax.set_title(f"Angular distribution  (n = {n_twins:,})")
    ax.legend()

    # (b) Deviation z-scores (100 bins)
    ax = axes[0, 1]
    ax.bar(centers, z_scores, width=edges[1] - edges[0],
           color="steelblue", alpha=0.7)
    ax.axhline(0, color="black", lw=0.5)
    for y in (-2, 2):
        ax.axhline(y, color="red", ls="--", lw=0.5, alpha=0.5)
    ax.set_xlabel("theta")
    ax.set_ylabel("z-score")
    ax.set_title(f"Deviation from uniform  (chi2 = {chi2:.1f}, "
                 f"{chi2_sigma:+.1f} sigma)")

    # (c) CDF comparison
    ax = axes[1, 0]
    step = max(1, n_twins // 2000)
    ax.plot(tcdf[::step], ecdf[::step], "b.", ms=1, alpha=0.5)
    ax.plot([0, 1], [0, 1], "r-", lw=1)
    ax.set_xlabel("Theoretical CDF (uniform)")
    ax.set_ylabel("Empirical CDF")
    ax.set_title(f"CDF comparison  (KS = {ks:.5f})")
    ax.set_aspect("equal")

    # (d) Angle vs prime size (sample)
    ax = axes[1, 1]
    n_sample = min(20000, n_twins)
    idx = np.random.default_rng(42).choice(n_twins, n_sample, replace=False)
    ax.scatter(split_primes[idx], angles[idx], s=0.3, alpha=0.25,
               color="steelblue")
    ax.set_xlabel("Prime p")
    ax.set_ylabel("theta")
    ax.set_title(f"Angle vs prime magnitude  (sample {n_sample:,})")

    fig.tight_layout()
    fig.savefig(OUTPUT / "angular_distribution.png", dpi=150)
    print(f"  saved  output/angular_distribution.png")

    # Detail plot -- fine-grained deviation
    fig2, axes2 = plt.subplots(1, 2, figsize=(14, 5))

    n_fine = 500
    counts_f, edges_f = np.histogram(angles, bins=n_fine, range=(0, pi4))
    exp_f = n_twins / n_fine
    centers_f = (edges_f[:-1] + edges_f[1:]) / 2
    z_fine = (counts_f - exp_f) / np.sqrt(exp_f)

    ax = axes2[0]
    ax.plot(centers_f, z_fine, "b-", lw=0.5, alpha=0.7)
    ax.axhline(0, color="red", lw=0.5)
    ax.set_xlabel("theta")
    ax.set_ylabel("z-score")
    ax.set_title("Fine-grained deviation (500 bins)")

    # smoothed
    win = 25
    kernel = np.ones(win) / win
    smooth = np.convolve(z_fine, kernel, mode="valid")
    sx = centers_f[win // 2 : win // 2 + len(smooth)]
    ax = axes2[1]
    ax.plot(sx, smooth, "b-", lw=1)
    ax.axhline(0, color="red", lw=0.5)
    ax.set_xlabel("theta")
    ax.set_ylabel("Smoothed z-score")
    ax.set_title(f"Moving average (window = {win})")

    fig2.tight_layout()
    fig2.savefig(OUTPUT / "angular_deviation.png", dpi=150)
    print(f"  saved  output/angular_deviation.png")

    plt.close("all")

    # 6. Save raw data
    np.savez(
        OUTPUT / "angular_data.npz",
        angles=angles,
        a_vals=a_vals,
        b_vals=b_vals,
        split_primes=split_primes,
        which_member=which_member,
        twins_p=twins_p,
    )
    print(f"  saved  output/angular_data.npz")

    t_end = perf_counter()
    print(f"\nTotal elapsed: {t_end - t0:.1f}s")


if __name__ == "__main__":
    main()
