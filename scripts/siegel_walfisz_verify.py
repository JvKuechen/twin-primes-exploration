"""
Numerical verification of Siegel-Walfisz for F-I primes.

For small moduli q, the discrepancy Delta should decay EXPONENTIALLY
in sqrt(log x), not just polynomially. We check this by computing
Delta at multiple x values and fitting the decay rate.

If Delta ~ x^{3/4} * exp(-c*sqrt(log x)), then:
  log(Delta / x^{3/4}) ~ -c * sqrt(log x)
  => linear in sqrt(log x)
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


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if ip[i]:
            ip[i * i :: 2 * i] = False
    return ip


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # We'll check at multiple thresholds up to 10^8
    LIMIT = 10**8
    print(f"Sieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 3)

    # Find all F-I values and which are prime
    print("Finding F-I primes ...")
    fi_primes = set()
    b_max = int(LIMIT**0.25)
    for b in range(1, b_max + 1):
        b4 = b**4
        if b4 >= LIMIT:
            break
        a_max = int(gmpy2.isqrt(LIMIT - b4))
        a_start = 1 if b % 2 == 0 else 2
        for a in range(a_start, a_max + 1, 2):
            v = a * a + b4
            if v <= LIMIT and is_prime[v]:
                fi_primes.add(v)

    fi_arr = np.array(sorted(fi_primes), dtype=np.int64)
    n_fi = len(fi_arr)
    print(f"  {n_fi:,} F-I primes up to {LIMIT:,}")

    # Test Siegel-Walfisz at small moduli
    test_moduli = [3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 29, 31]
    thresholds = [10**k for k in range(4, 9)]  # 10^4 to 10^8

    print(f"\n{'q':>4} {'a':>3}", end="")
    for x in thresholds:
        print(f" {'x=' + f'{x:.0e}':>12}", end="")
    print()
    print("-" * (10 + 13 * len(thresholds)))

    # For each modulus q, compute max discrepancy at each threshold
    results = {}

    for q in test_moduli:
        max_disc_by_x = []
        for x in thresholds:
            mask = fi_arr <= x
            primes_up_to_x = fi_arr[mask]
            n_x = len(primes_up_to_x)
            if n_x < 10:
                max_disc_by_x.append(0)
                continue

            # Compute local density
            local = np.zeros(q)
            for bb in range(q):
                bb4 = pow(bb, 4, q)
                for aa in range(q):
                    v = (aa * aa + bb4) % q
                    local[v] += 1
            local /= q * q

            # Expected count per class
            coprime = np.array([gcd(r, q) == 1 for r in range(q)])
            total_local = local[coprime].sum()
            expected = np.zeros(q)
            if total_local > 0:
                expected[coprime] = n_x * local[coprime] / total_local

            # Observed count
            obs = np.bincount(primes_up_to_x.astype(int) % q, minlength=q).astype(float)

            # Max discrepancy
            disc = np.abs(obs - expected)
            disc[~coprime] = 0
            max_d = disc.max()
            max_disc_by_x.append(max_d)

        results[q] = max_disc_by_x

        # Print the row (show max discrepancy normalized by N = n_x)
        worst_a = "max"
        print(f"{q:>4} {worst_a:>3}", end="")
        for i, x in enumerate(thresholds):
            d = max_disc_by_x[i]
            mask = fi_arr <= x
            n_x = mask.sum()
            if n_x > 0:
                # Normalized: Delta / N
                norm = d / max(n_x, 1)
                print(f" {norm:>12.6f}", end="")
            else:
                print(f" {'--':>12}", end="")
        print()

    # Check decay rate
    print(f"\n--- Decay analysis ---")
    print("If Siegel-Walfisz holds: log(Delta/N) ~ -c * sqrt(log x)")
    print(f"\n{'q':>4} {'slope':>10} {'intercept':>10} {'R^2':>8} {'verdict':>20}")
    print("-" * 55)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    ax = axes[0]
    for q in test_moduli:
        discs = results[q]
        sqrt_log_x = [np.sqrt(np.log(x)) for x in thresholds]
        log_disc_over_N = []
        valid_slx = []
        for i, x in enumerate(thresholds):
            mask = fi_arr <= x
            n_x = mask.sum()
            if n_x > 0 and discs[i] > 0:
                log_disc_over_N.append(np.log(discs[i] / n_x))
                valid_slx.append(sqrt_log_x[i])

        if len(valid_slx) >= 3:
            # Linear fit: log(D/N) = a + b * sqrt(log x)
            coeffs = np.polyfit(valid_slx, log_disc_over_N, 1)
            slope, intercept = coeffs
            # R^2
            predicted = np.polyval(coeffs, valid_slx)
            ss_res = np.sum((np.array(log_disc_over_N) - predicted)**2)
            ss_tot = np.sum((np.array(log_disc_over_N) - np.mean(log_disc_over_N))**2)
            r2 = 1 - ss_res / max(ss_tot, 1e-10)

            verdict = "SW holds" if slope < -0.1 and r2 > 0.5 else "inconclusive"
            print(f"{q:>4} {slope:>10.4f} {intercept:>10.4f} {r2:>8.4f} {verdict:>20}")

            ax.plot(valid_slx, log_disc_over_N, "o-", ms=4, label=f"q={q}")

    ax.set_xlabel("sqrt(log x)")
    ax.set_ylabel("log(Delta / N)")
    ax.set_title("Siegel-Walfisz decay check\n(should be linear with negative slope)")
    ax.legend(fontsize=6, ncol=2)

    # (b) Normalized discrepancy vs x
    ax = axes[1]
    for q in [3, 5, 7, 11, 13]:
        discs = results[q]
        norms = []
        for i, x in enumerate(thresholds):
            mask = fi_arr <= x
            n_x = mask.sum()
            if n_x > 0:
                norms.append(discs[i] / n_x)
            else:
                norms.append(0)
        ax.semilogy(thresholds, norms, "o-", ms=5, label=f"q={q}")

    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("max |Delta| / pi_F(x)")
    ax.set_title("Normalized discrepancy vs x\n(should decrease)")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "siegel_walfisz.png", dpi=150)
    print(f"\nsaved output/siegel_walfisz.png")
    print(f"Total: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
