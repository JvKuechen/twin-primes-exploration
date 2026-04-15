"""
Twin primes as n^2 - 1 factorization.

p and p+2 are twin primes iff n^2 - 1 has exactly 2 prime factors
(where n = p+1).

This script explores the "factorization spectrum" of n^2 - 1:
  Omega(n^2-1) = total prime factors with multiplicity
  omega(n^2-1) = distinct prime factors

Twin primes: Omega = 2 (the minimum for n > 2)
Almost-twins: Omega = 3 (one factor is semiprime)
Etc.

Does the spectrum of Omega(n^2-1) have exploitable structure?
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
LIMIT = 10**6


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(ip.shape[0]**0.5) + 1, 2):
        if ip[i]:
            ip[i*i::2*i] = False
    return ip


def count_omega(n, is_prime):
    """Count total prime factors with multiplicity."""
    if n <= 1:
        return 0
    count = 0
    temp = n
    for p in range(2, min(int(temp**0.5) + 2, len(is_prime))):
        if not is_prime[p]:
            continue
        while temp % p == 0:
            count += 1
            temp //= p
    if temp > 1:
        count += 1
    return count


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("TWIN PRIMES AS n^2 - 1 FACTORIZATION")
    print("=" * 60)

    is_prime = sieve_primes(LIMIT + 10)  # only need primes up to LIMIT for trial division

    # ================================================================
    # Part 1: Omega(n^2-1) spectrum
    # ================================================================
    print(f"\nPart 1: Spectrum of Omega(n^2-1) for n up to {LIMIT:,}")

    omegas = []
    twin_count = 0
    n_values = list(range(3, LIMIT, 2))  # odd n only (even n gives odd*odd+1)
    # Actually n^2-1 = (n-1)(n+1). For n even: both n-1,n+1 odd. For n odd: both even.
    # For twin primes p,p+2: n=p+1 is even (since p is odd). So check even n.
    n_values = list(range(4, LIMIT, 2))  # even n: n-1 and n+1 are both odd

    for n in n_values:
        # Omega(n^2-1) = Omega(n-1) + Omega(n+1) since gcd(n-1,n+1) | 2 and both odd
        omega = count_omega(n - 1, is_prime) + count_omega(n + 1, is_prime)
        omegas.append(omega)
        if omega == 2:
            twin_count += 1

    omegas = np.array(omegas)
    n_arr = np.array(n_values)

    print(f"  Even n from 4 to {LIMIT}: {len(n_values):,} values")
    print(f"  Twin primes (Omega=2): {twin_count:,}")
    print(f"\n  Omega distribution:")
    for k in range(2, 15):
        cnt = np.sum(omegas == k)
        pct = 100 * cnt / len(omegas)
        marker = " <-- TWINS" if k == 2 else ""
        print(f"    Omega={k:>2}: {cnt:>8,} ({pct:>6.2f}%){marker}")

    # ================================================================
    # Part 2: Does the spectrum have useful structure?
    # ================================================================
    print(f"\nPart 2: Structure in the spectrum")

    # Mean and variance of Omega(n^2-1)
    print(f"  Mean Omega: {omegas.mean():.4f}")
    print(f"  Std Omega:  {omegas.std():.4f}")
    print(f"  Expected (Erdos-Kac): mean ~ 2*log(log(N^2)) = "
          f"{2*np.log(np.log(LIMIT**2)):.4f}")

    # ================================================================
    # Part 3: n^2-1 in number rings
    # ================================================================
    print(f"\nPart 3: n^2-1 in algebraic structures")

    # n^2 - 1 = (n-1)(n+1) -- always factors in Z
    # In Z[i]: n^2 - 1 = n^2 - 1. Not a norm form.
    # In Z[sqrt(2)]: norm(n + sqrt(2)) = n^2 - 2. Close but off by 1.
    # In Z[sqrt(-1)]: n^2 + 1 factors. But we have n^2 - 1.

    # The closest fit: n^2 - 1 = (n-1)(n+1)
    # This is already FULLY FACTORED in Z. No algebraic ring gives
    # additional factorization.

    # BUT: what about n^2 - 1 modulo small primes?
    print(f"\n  n^2-1 mod small primes (for twin-producing n):")
    print(f"  (These are the mod conditions that n must satisfy)")

    for q in [3, 5, 7, 11, 13]:
        residues = set()
        for n in range(q):
            val = (n * n - 1) % q
            # For twins: val must not be divisible by q
            # (unless q divides one of n-1, n+1 and that factor IS q)
            nm1 = (n - 1) % q
            np1 = (n + 1) % q
            if nm1 != 0 and np1 != 0:
                residues.add(n % q)
        frac = len(residues) / q
        print(f"    q={q:>2}: {len(residues)}/{q} valid residues "
              f"({100*frac:.0f}%), residues={sorted(residues)}")

    # ================================================================
    # Part 4: The 3-4-5 connection
    # ================================================================
    print(f"\nPart 4: Pythagorean triple connection")

    # Twin primes (p, p+2) give Pythagorean-like relationship:
    # p^2 + (p+1)^2 = 2p^2 + 2p + 1
    # (p+2)^2 - p^2 = 4p + 4 = 4(p+1)

    # For actual Pythagorean triples with twin prime legs:
    # a = m^2-1, c = m^2+1 both prime, b = 2m
    print("  Pythagorean triples (m^2-1, 2m, m^2+1) with twin prime legs:")
    for m in range(2, 200):
        a = m * m - 1
        c = m * m + 1
        if gmpy2.is_prime(a) and gmpy2.is_prime(c):
            print(f"    m={m}: ({a}, {2*m}, {c}) -- "
                  f"twin primes {a}, {c}")

    # ================================================================
    # Part 5: Omega(n^2-1) = 2 as a sieve target
    # ================================================================
    print(f"\nPart 5: Can we sieve for Omega(n^2-1) = 2?")

    # The condition Omega(n^2-1) = 2 means (n-1)(n+1) has exactly 2
    # prime factors total. Since n-1 and n+1 are coprime (they differ
    # by 2, and for even n both are odd), the factorizations are
    # independent. So Omega(n^2-1) = Omega(n-1) + Omega(n+1).

    # Omega = 2 requires: Omega(n-1) = 1 AND Omega(n+1) = 1
    # i.e., BOTH n-1 and n+1 are prime.

    # This is EXACTLY the twin prime condition.
    # No simplification from the n^2-1 framing.

    # HOWEVER: Omega(n^2-1) <= 3 is weaker (Chen-type).
    # This requires: one of n-1, n+1 is prime, the other has at most
    # 2 prime factors. This IS provable (it's essentially Chen's theorem).

    chen_count = np.sum(omegas <= 3)
    twin_count2 = np.sum(omegas == 2)
    print(f"  Omega(n^2-1) = 2 (twin primes): {twin_count2:,}")
    print(f"  Omega(n^2-1) <= 3 (Chen-type):  {chen_count:,}")
    print(f"  Twins as fraction of Chen: "
          f"{100*twin_count2/max(chen_count,1):.1f}%")

    # ================================================================
    # Part 6: Honest assessment
    # ================================================================
    print(f"\n" + "=" * 60)
    print("ASSESSMENT")
    print("=" * 60)
    print(f"""
  The n^2-1 framing is equivalent to the original twin prime problem:
    Omega(n^2-1) = 2  <==>  n-1 and n+1 are both prime

  This doesn't simplify because n^2-1 ALWAYS factors as (n-1)(n+1)
  in Z, and the two factors are coprime. So Omega splits additively:
    Omega(n^2-1) = Omega(n-1) + Omega(n+1)

  Detecting Omega = 2 requires detecting Omega = 1 for EACH factor
  independently. Same wall.

  The n^2-1 framing DOES connect to:
  - Pythagorean triples (for twin pairs straddling squares)
  - The polynomial sieve literature (Omega of polynomial values)
  - Chen's theorem (Omega <= 3 is provable, giving almost-twin results)

  But it doesn't bypass the parity barrier for the same reason
  everything else doesn't: we need to detect exact primality of
  BOTH factors, and that requires the Mobius sign.
""")

    # ================================================================
    # Plot
    # ================================================================
    print("Plotting ...")
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    ax = axes[0]
    bins = np.arange(1.5, 18.5)
    ax.hist(omegas, bins=bins, density=True, color="steelblue",
            alpha=0.7, edgecolor="none")
    ax.axvline(2, color="red", lw=2, label="Twins (Omega=2)")
    ax.set_xlabel("Omega(n^2 - 1)")
    ax.set_ylabel("Fraction")
    ax.set_title("Factorization spectrum of n^2 - 1")
    ax.legend()

    ax = axes[1]
    # Twin density vs n
    win = 1000
    twin_indicator = (omegas == 2).astype(float)
    running = np.convolve(twin_indicator, np.ones(win)/win, mode="valid")
    sx = n_arr[win//2:win//2+len(running)]
    ax.plot(sx, running, "b-", lw=0.5)
    # Expected: C/(log n)^2
    expected = 1.32 / np.log(sx.astype(float))**2
    ax.plot(sx, expected, "r--", lw=1, label="C/(log n)^2")
    ax.set_xlabel("n")
    ax.set_ylabel("Twin density")
    ax.set_title("Twin prime density vs n")
    ax.legend()

    ax = axes[2]
    # Omega distribution by n size
    quartile_bounds = np.percentile(n_arr, [25, 50, 75, 100])
    for i, (lo, hi) in enumerate(zip([0] + list(quartile_bounds[:-1]),
                                      quartile_bounds)):
        mask = (n_arr >= lo) & (n_arr < hi)
        if mask.sum() > 0:
            ax.hist(omegas[mask], bins=bins, density=True, alpha=0.4,
                    label=f"Q{i+1}")
    ax.set_xlabel("Omega(n^2-1)")
    ax.set_ylabel("Fraction")
    ax.set_title("Spectrum shifts right with n (more factors)")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "n_squared_minus_1.png", dpi=150)
    print(f"  saved output/n_squared_minus_1.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
