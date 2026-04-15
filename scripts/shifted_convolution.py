"""
The shifted convolution approach.

S(N) = sum_{n<=N} r(n) * r(n+2) has a known asymptotic: C*N + O(sqrt(N))

This counts ALL pairs where both n and n+2 are representable as c^2+2d^2.
Twin primes (where both are prime) contribute exactly 1 each.

S(N) = twin_count + composite_contribution

If composite_contribution < C*N, then twin_count > 0.

This script:
  1. Computes S(N) directly and verifies the asymptotic
  2. Decomposes S(N) into prime-prime, prime-composite, composite-prime,
     composite-composite contributions
  3. Checks: what fraction of S(N) comes from twin primes?
  4. Does this fraction stabilize or grow?
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
LIMIT = 2 * 10**6  # moderate limit for full r(n) computation


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(ip.shape[0]**0.5) + 1, 2):
        if ip[i]:
            ip[i*i::2*i] = False
    return ip


def compute_all_r(limit):
    """Compute r(n) for all n up to limit using sieve-like method."""
    r = np.zeros(limit, dtype=np.int32)
    d_max = int(np.sqrt(limit / 2)) + 1
    for d in range(0, d_max + 1):
        c_max = int(np.sqrt(max(0, limit - 1 - 2 * d * d)))
        for c in range(1, c_max + 1):
            n = c * c + 2 * d * d
            if n < limit:
                r[n] += 1
    return r


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("SHIFTED CONVOLUTION DECOMPOSITION")
    print("=" * 60)
    print(f"Limit: {LIMIT:,}")

    # Compute r(n) for all n
    print("\nComputing r(n) for all n ...")
    r = compute_all_r(LIMIT + 3)
    is_prime = sieve_primes(LIMIT + 3)
    t1 = perf_counter()
    print(f"  done ({t1-t0:.1f}s)")

    # ================================================================
    # Part 1: The shifted convolution S(N)
    # ================================================================
    print("\nPart 1: Shifted convolution S(N) = sum r(n)*r(n+2)")

    # Compute at multiple thresholds
    thresholds = [10**k for k in range(3, 7) if 10**k <= LIMIT]
    thresholds.append(LIMIT)

    print(f"\n  {'N':>10} {'S(N)':>10} {'S/N':>8} {'twin':>8} "
          f"{'twin/S':>8} {'pp':>8} {'pc+cp':>8} {'cc':>8}")

    results = []

    for N in thresholds:
        # S(N) = sum_{n=1}^{N} r(n) * r(n+2)
        rn = r[:N].astype(np.int64)
        rn2 = r[2:N+2].astype(np.int64)
        S = int(np.sum(rn * rn2))

        # Decompose
        prime_n = is_prime[:N]
        prime_n2 = is_prime[2:N+2]

        pp = int(np.sum(rn * rn2 * prime_n * prime_n2))  # both prime
        pc = int(np.sum(rn * rn2 * prime_n * (~prime_n2)))  # n prime, n+2 not
        cp = int(np.sum(rn * rn2 * (~prime_n) * prime_n2))  # n not, n+2 prime
        cc = int(np.sum(rn * rn2 * (~prime_n) * (~prime_n2)))  # both composite

        twin_frac = pp / max(S, 1)
        results.append((N, S, pp, pc, cp, cc))

        print(f"  {N:>10,} {S:>10,} {S/N:>8.4f} {pp:>8,} "
              f"{twin_frac:>8.4f} {pp:>8,} {pc+cp:>8,} {cc:>8,}")

    # ================================================================
    # Part 2: What fraction of S(N) is twin primes?
    # ================================================================
    print("\nPart 2: Twin fraction of S(N)")

    Ns = [r[0] for r in results]
    twin_fracs = [r[2] / max(r[1], 1) for r in results]
    for N, frac in zip(Ns, twin_fracs):
        print(f"  N={N:>10,}: twin fraction = {frac:.6f}")

    # Is the fraction increasing or decreasing?
    if len(twin_fracs) >= 2:
        if twin_fracs[-1] > twin_fracs[0]:
            print(f"\n  Twin fraction is INCREASING with N")
        else:
            print(f"\n  Twin fraction is DECREASING with N")

    # ================================================================
    # Part 3: Can we bound the composite contribution?
    # ================================================================
    print("\nPart 3: Composite contribution analysis")

    N = LIMIT
    rn = r[:N].astype(np.int64)
    rn2 = r[2:N+2].astype(np.int64)
    prime_n = is_prime[:N]
    prime_n2 = is_prime[2:N+2]

    # For composite n+2: what's the distribution of r(n+2)?
    comp_mask = ~prime_n2 & (rn2 > 0)
    if comp_mask.sum() > 0:
        r_comp = rn2[comp_mask]
        print(f"  Composite n+2 with r > 0: {comp_mask.sum():,}")
        print(f"  Mean r(n+2) for composites: {r_comp.mean():.4f}")
        print(f"  Composites with r=1: {np.sum(r_comp == 1):,} "
              f"({100*np.sum(r_comp==1)/len(r_comp):.2f}%)")
        print(f"  Composites with r>=2: {np.sum(r_comp >= 2):,} "
              f"({100*np.sum(r_comp>=2)/len(r_comp):.2f}%)")

    # The composite-composite contribution per pair
    cc_mask = (~prime_n) & (~prime_n2) & (rn > 0) & (rn2 > 0)
    if cc_mask.sum() > 0:
        cc_products = (rn * rn2)[cc_mask]
        print(f"\n  Composite-composite pairs: {cc_mask.sum():,}")
        print(f"  Mean r(n)*r(n+2) for cc: {cc_products.mean():.4f}")
        print(f"  Total cc contribution: {cc_products.sum():,}")

    # ================================================================
    # Part 4: The key ratio
    # ================================================================
    print("\n" + "=" * 60)
    print("KEY ANALYSIS")
    print("=" * 60)

    N = LIMIT
    S = results[-1][1]
    pp = results[-1][2]
    composite_total = S - pp

    print(f"""
  S(N) = {S:,}  (total shifted convolution)
  Twin contribution = {pp:,}  (r(n)*r(n+2) where both prime)
  Composite contribution = {composite_total:,}

  Twin fraction: {pp/S:.6f}
  Composite fraction: {composite_total/S:.6f}

  The asymptotic: S(N) ~ C*N with C = {S/N:.6f}
  Twin count ~ {pp:,}, growing as ~ {pp} / {N} * N = {pp/N:.6f} * N

  For the proof approach to work, we need:
    twin_count > 0 for all large N
  Which requires:
    twin_fraction > 0 as N -> infinity

  Observed twin fraction: {pp/S:.6f}
  This is {'POSITIVE and stable' if pp/S > 0.001 else 'concerning -- very small'}
""")

    # The twin fraction should scale as 1/(log N)^2 relative to the total
    # (since primes have density 1/log N, twin primes 1/(log N)^2)
    # while S(N)/N is constant.
    # So twin_fraction ~ C'/(log N)^2 -> 0 as N -> inf.

    print("  CRITICAL OBSERVATION:")
    print(f"  Twin fraction ~ 1/(log N)^2 * constant")
    print(f"  At N={N:,}: log(N)^2 = {np.log(N)**2:.1f}")
    print(f"  twin_frac * log(N)^2 = {pp/S * np.log(N)**2:.4f}")
    print(f"  If this product is CONSTANT, then twin_count ~ C'*N/(log N)^2")
    print(f"  which is exactly the Hardy-Littlewood prediction!")

    # Check at multiple N
    print(f"\n  twin_frac * (log N)^2 at each threshold:")
    for N_val, S_val, pp_val, _, _, _ in results:
        if S_val > 0 and pp_val > 0:
            product = (pp_val / S_val) * np.log(N_val)**2
            print(f"    N={N_val:>10,}: {product:.4f}")

    # ================================================================
    # Plots
    # ================================================================
    print("\nPlotting ...")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    ax = axes[0]
    Ns_arr = np.array([r[0] for r in results])
    Ss = np.array([r[1] for r in results])
    ax.plot(Ns_arr, Ss / Ns_arr, "bo-", ms=6)
    ax.set_xlabel("N")
    ax.set_ylabel("S(N) / N")
    ax.set_title("Shifted convolution: S(N)/N (should stabilize)")
    ax.set_xscale("log")

    ax = axes[1]
    pps = np.array([r[2] for r in results])
    ax.plot(Ns_arr, pps / Ss, "bo-", ms=6, label="twin/S")
    ax.set_xlabel("N")
    ax.set_ylabel("Twin fraction of S(N)")
    ax.set_title("What fraction of S(N) is twin primes?")
    ax.set_xscale("log")
    ax.legend()

    ax = axes[2]
    products = [(r[2]/r[1]) * np.log(r[0])**2 for r in results if r[1] > 0 and r[2] > 0]
    ax.plot(Ns_arr[:len(products)], products, "ro-", ms=6)
    ax.set_xlabel("N")
    ax.set_ylabel("twin_frac * (log N)^2")
    ax.set_title("Should be CONSTANT if H-L holds")
    ax.set_xscale("log")

    fig.tight_layout()
    fig.savefig(OUTPUT / "shifted_convolution.png", dpi=150)
    print(f"  saved output/shifted_convolution.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
