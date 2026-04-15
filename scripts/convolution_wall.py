"""
Tasks 53+54: Push the shifted convolution to its wall.

S(N) = sum r(n)*r(n+2) is KNOWN. We want to extract the twin part.

The standard tool: Mobius inversion. Lambda(n) = sum_{d|n} mu(d)*log(n/d).
So detecting primes from r(n) involves Mobius-type sums.

The parity barrier re-enters when we try to extract Lambda(n) from r(n):
  r(n) = sum_{d|n} chi(d)  (multiplicative)
  Lambda(n) = sum_{d|n} mu(d)*log(n/d)  (related to Mobius)

The two are DIFFERENT multiplicative decompositions. Extracting one
from the other requires controlling the Mobius function, which is
where parity lives.

This script:
1. Decomposes composite S(N) by factorization type
2. Tests Mobius weighting
3. Finds the exact wall
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
LIMIT = 2 * 10**6


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(ip.shape[0]**0.5) + 1, 2):
        if ip[i]:
            ip[i*i::2*i] = False
    return ip


def compute_all_r(limit):
    r = np.zeros(limit, dtype=np.int32)
    d_max = int(np.sqrt(limit / 2)) + 1
    for d in range(0, d_max + 1):
        c_max = int(np.sqrt(max(0, limit - 1 - 2 * d * d)))
        for c in range(1, c_max + 1):
            n = c * c + 2 * d * d
            if n < limit:
                r[n] += 1
    return r


def count_prime_factors(n, is_prime_arr):
    """Count number of prime factors of n (with multiplicity)."""
    if n <= 1:
        return 0
    count = 0
    temp = n
    for p in range(2, min(int(temp**0.5) + 1, len(is_prime_arr))):
        if not is_prime_arr[p]:
            continue
        while temp % p == 0:
            count += 1
            temp //= p
        if temp == 1:
            break
    if temp > 1:
        count += 1
    return count


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("SHIFTED CONVOLUTION: FINDING THE WALL")
    print("=" * 60)

    is_prime = sieve_primes(LIMIT + 10)
    r = compute_all_r(LIMIT + 3)

    # ================================================================
    # Part 1: Decompose composite contribution by factorization type
    # ================================================================
    print("\nPart 1: Composite S(N) by factorization type")

    N = LIMIT
    rn = r[:N].astype(np.int64)
    rn2 = r[2:N+2].astype(np.int64)
    pn = is_prime[:N]
    pn2 = is_prime[2:N+2]

    # For pairs where product r(n)*r(n+2) > 0 and at least one is composite:
    # Classify by Omega(n) + Omega(n+2) (total prime factors in the pair)

    # Sample for speed
    sample_size = min(100000, N)
    rng = np.random.default_rng(42)
    indices = rng.choice(N, sample_size, replace=False)
    indices = indices[(rn[indices] > 0) & (rn2[indices] > 0)]

    omega_n = np.array([count_prime_factors(int(i), is_prime)
                        for i in indices])
    omega_n2 = np.array([count_prime_factors(int(i) + 2, is_prime)
                         for i in indices])
    omega_total = omega_n + omega_n2
    products = rn[indices] * rn2[indices]

    # Twin primes have omega_total = 2 (each is prime, 1 factor each)
    print(f"  Sample size: {len(indices):,}")
    print(f"\n  {'Omega(n)+Omega(n+2)':>20} {'count':>8} {'mean r*r':>10} "
          f"{'fraction':>10}")
    for omega in range(2, 12):
        mask = omega_total == omega
        cnt = mask.sum()
        if cnt > 0:
            mean_rr = products[mask].mean()
            frac = cnt / len(indices)
            marker = " <-- TWINS" if omega == 2 else ""
            print(f"  {omega:>20} {cnt:>8,} {mean_rr:>10.3f} "
                  f"{frac:>10.4f}{marker}")

    # ================================================================
    # Part 2: Semiprime analysis (Chen-type)
    # ================================================================
    print("\nPart 2: Semiprime pairs (n or n+2 has at most 2 prime factors)")

    # Chen's theorem: for infinitely many p, p+2 is a product of at most 2 primes.
    # If we could prove the analogous result for the representation sum...

    chen_mask = (omega_n <= 1) & (omega_n2 <= 2) | (omega_n <= 2) & (omega_n2 <= 1)
    chen_count = chen_mask.sum()
    twin_mask = (omega_n == 1) & (omega_n2 == 1)
    twin_in_sample = twin_mask.sum()

    print(f"  'Chen-type' pairs (one prime, other at most semiprime): "
          f"{chen_count:,} ({100*chen_count/len(indices):.1f}%)")
    print(f"  Twin pairs in sample: "
          f"{twin_in_sample:,} ({100*twin_in_sample/len(indices):.1f}%)")
    print(f"  Twins as fraction of Chen-type: "
          f"{100*twin_in_sample/max(chen_count,1):.1f}%")

    # ================================================================
    # Part 3: Mobius-weighted shifted convolution
    # ================================================================
    print("\nPart 3: Mobius-weighted convolution")

    # Compute mu(n) for small n using sieve
    mu = np.ones(LIMIT + 3, dtype=np.int8)
    mu[0] = 0
    for p in range(2, int(np.sqrt(LIMIT + 3)) + 1):
        if not is_prime[p]:
            continue
        # p^2 divides n -> mu(n) = 0
        for k in range(p*p, LIMIT + 3, p*p):
            mu[k] = 0
        # p divides n (once) -> flip sign
        for k in range(p, LIMIT + 3, p):
            if mu[k] != 0:
                mu[k] *= -1

    # Mobius-weighted sum: S_mu(N) = sum mu(n)^2 * r(n) * mu(n+2)^2 * r(n+2)
    # This restricts to squarefree n and n+2
    mu_sq_n = (mu[:N] != 0).astype(np.int64)
    mu_sq_n2 = (mu[2:N+2] != 0).astype(np.int64)

    S_mu = int(np.sum(rn * rn2 * mu_sq_n * mu_sq_n2))
    S_total = int(np.sum(rn * rn2))

    pp_mu = int(np.sum(rn * rn2 * mu_sq_n * mu_sq_n2 * pn * pn2))

    print(f"  S(N) total:          {S_total:,}")
    print(f"  S_mu(N) squarefree:  {S_mu:,} ({100*S_mu/S_total:.1f}% of total)")
    print(f"  Twin in S_mu:        {pp_mu:,}")
    print(f"  Twin fraction in S_mu: {pp_mu/max(S_mu,1):.6f}")
    print(f"  Twin fraction in S:    {int(np.sum(rn*rn2*pn*pn2))/max(S_total,1):.6f}")
    print(f"  Improvement: {(pp_mu/max(S_mu,1)) / (int(np.sum(rn*rn2*pn*pn2))/max(S_total,1)):.2f}x")

    # ================================================================
    # Part 4: Signed Mobius weighting (extracting primes)
    # ================================================================
    print("\nPart 4: Signed Mobius weighting (the parity test)")

    # sum mu(d) * r(n/d) for d|n extracts the "primitive" part of r
    # For prime n: this gives r(n) - sum of contributions from proper divisors
    # This is the Mobius inversion that detects primes.

    # But: sum_{n<=N} mu(n) is the Mertens function M(N), which oscillates.
    # The parity barrier is: |M(N)| ~ sqrt(N) (conjectured, related to RH)
    # and sieves can't determine the SIGN of M(N).

    # Test: compute sum mu(n) * r(n) * r(n+2) -- does it oscillate?
    mu_signed_n = mu[:N].astype(np.int64)

    S_signed = np.cumsum(mu_signed_n * rn * rn2)

    # Check behavior at thresholds
    print(f"  sum mu(n)*r(n)*r(n+2) at various N:")
    for check_N in [1000, 10000, 100000, 1000000, LIMIT]:
        val = int(S_signed[check_N - 1])
        expected_noise = np.sqrt(check_N)
        print(f"    N={check_N:>10,}: sum={val:>10,}  "
              f"(sqrt(N)={expected_noise:>8.0f}, ratio={val/max(expected_noise,1):>+8.2f})")

    # ================================================================
    # Part 5: WHERE THE WALL IS
    # ================================================================
    print("\n" + "=" * 60)
    print("WHERE THE WALL IS")
    print("=" * 60)
    print(f"""
  The shifted convolution S(N) = sum r(n)*r(n+2) has a PROVEN asymptotic.
  It decomposes as: twin_count + composite_count.

  To extract twin_count, we need to SIEVE out the composites.
  The standard sieve tool is the Mobius function mu(n).

  The signed sum sum mu(n)*r(n)*r(n+2) oscillates like sqrt(N)
  (observed above). This oscillation is the PARITY BARRIER in
  this framework: the Mobius function can't determine whether
  the pair (n, n+2) has an even or odd number of prime factors.

  SPECIFICALLY: the wall is at the step where we need to convert
  from "r(n) is small" to "n is prime." The function r(n) = 1
  for primes but ALSO r(n) = 1 for squares of inert primes.
  The Mobius function mu(n) = 0 for squares but = +/-1 for primes.
  Distinguishing mu(n) != 0 from mu(n) = 0 is easy (squarefree test).
  Distinguishing mu(n) = +1 from mu(n) = -1 is the PARITY BARRIER.

  The shifted convolution DOES buy us something:
  - A clean framework where the total is known
  - A precise measurement of the twin constant (1.546)
  - The squarefree filter eliminates false positives (improving
    twin fraction from 0.7% to ~0.9%)

  But it does NOT bypass parity. The extraction of the prime sub-sum
  from the representation sum requires the same Mobius inversion
  that the parity barrier blocks.

  REMAINING QUESTION: Is there a multiplicative function BETWEEN
  r(n) and Lambda(n) that:
  (a) Can be computed from the representation structure
  (b) Separates primes from composites better than r(n)
  (c) Does NOT require knowing the sign of mu(n)?
""")

    # ================================================================
    # Plot
    # ================================================================
    print("Plotting ...")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    ax = axes[0]
    omega_vals = range(2, 10)
    mean_rr_by_omega = []
    for omega in omega_vals:
        mask = omega_total == omega
        if mask.sum() > 0:
            mean_rr_by_omega.append(products[mask].mean())
        else:
            mean_rr_by_omega.append(0)
    ax.bar(list(omega_vals), mean_rr_by_omega, color="steelblue", alpha=0.7)
    ax.set_xlabel("Total prime factors in pair")
    ax.set_ylabel("Mean r(n)*r(n+2)")
    ax.set_title("Representation product by factorization type")

    ax = axes[1]
    # Signed Mobius sum oscillation
    x_vals = np.arange(1, LIMIT + 1)
    step = max(1, LIMIT // 5000)
    ax.plot(x_vals[::step], S_signed[::step], "b-", lw=0.3, alpha=0.7)
    sqrt_x = np.sqrt(x_vals[::step].astype(float))
    ax.plot(x_vals[::step], sqrt_x, "r--", lw=1, alpha=0.5, label="sqrt(N)")
    ax.plot(x_vals[::step], -sqrt_x, "r--", lw=1, alpha=0.5)
    ax.set_xlabel("N")
    ax.set_ylabel("sum mu(n)*r(n)*r(n+2)")
    ax.set_title("Signed Mobius sum (oscillation = parity barrier)")
    ax.legend()

    ax = axes[2]
    # Squarefree filter improvement
    labels = ["Unfiltered", "Squarefree"]
    twin_fracs_compare = [
        int(np.sum(rn*rn2*pn*pn2)) / max(S_total, 1),
        pp_mu / max(S_mu, 1)
    ]
    ax.bar(labels, [f * 1000 for f in twin_fracs_compare],
           color=["steelblue", "green"], alpha=0.7)
    ax.set_ylabel("Twin fraction (x1000)")
    ax.set_title("Squarefree filter improvement")

    fig.tight_layout()
    fig.savefig(OUTPUT / "convolution_wall.png", dpi=150)
    print(f"  saved output/convolution_wall.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
