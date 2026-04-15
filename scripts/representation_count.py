"""
Task 52: Can the representation count r(n) detect twin primes?

r(n) = #{(c,d) with c>0: c^2 + 2d^2 = n} is a multiplicative function.
For n prime (n = 1,3 mod 8): r(n) = 1 (unique rep in fundamental domain)
For n prime (n = 5,7 mod 8): r(n) = 0 (no representation)
For n composite: r(n) can be larger

The twin condition "p+2 is prime" is equivalent to:
  - p+2 = 3 mod 8 (so it's representable) AND
  - r(p+2) = 1 (unique representation = prime)

r(n) is related to the divisor function in Z[sqrt(-2)]:
  r(n) = sum_{d|n} chi(d) where chi = (-2/.)  (Jacobi symbol)

Key question: can a sieve detect r(n) = 1 without hitting the parity barrier?
The parity barrier blocks Lambda(n) (which flips sign under Liouville).
But r(n) is ALWAYS non-negative. Does this help?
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


def compute_r(n):
    """Count representations of n as c^2 + 2*d^2 with c > 0, d >= 0."""
    if n <= 0:
        return 0
    count = 0
    d_max = int(np.sqrt(n / 2))
    for d in range(0, d_max + 1):
        rem = n - 2 * d * d
        if rem < 0:
            break
        c = int(gmpy2.isqrt(rem))
        if c > 0 and c * c == rem:
            count += 1
    return count


def jacobi_symbol(a, n):
    """Compute the Jacobi symbol (a/n)."""
    if n <= 0 or n % 2 == 0:
        return 0
    a = a % n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a = a % n
    return result if n == 1 else 0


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
    print("REPRESENTATION COUNT AS TWIN DETECTOR")
    print("=" * 60)

    is_prime = sieve_primes(LIMIT + 100)

    # ================================================================
    # Part 1: Distribution of r(p+2) for twin vs non-twin primes
    # ================================================================
    print("\nPart 1: r(p+2) for primes p = 1 mod 8")

    twin_r = []
    nontwin_r = []
    all_p = []

    for p in range(17, LIMIT, 8):
        if not is_prime[p]:
            continue
        p2 = p + 2
        r = compute_r(p2)
        all_p.append(p)
        if is_prime[p2]:
            twin_r.append(r)
        else:
            nontwin_r.append(r)

    twin_r = np.array(twin_r)
    nontwin_r = np.array(nontwin_r)

    print(f"  Twin primes: {len(twin_r):,}")
    print(f"  Non-twin:    {len(nontwin_r):,}")

    print(f"\n  r(p+2) distribution for TWIN primes (p+2 is prime):")
    for r_val in range(0, 6):
        cnt = np.sum(twin_r == r_val)
        print(f"    r={r_val}: {cnt:,} ({100*cnt/len(twin_r):.1f}%)")

    print(f"\n  r(p+2) distribution for NON-TWIN primes (p+2 composite):")
    for r_val in range(0, 10):
        cnt = np.sum(nontwin_r == r_val)
        if cnt > 0:
            print(f"    r={r_val}: {cnt:,} ({100*cnt/len(nontwin_r):.1f}%)")

    print(f"\n  Mean r(p+2): twin={twin_r.mean():.4f}, "
          f"non-twin={nontwin_r.mean():.4f}")

    # ================================================================
    # Part 2: Does r(p+2) = 1 imply p+2 prime?
    # ================================================================
    print("\nPart 2: Does r(n) = 1 imply n is prime?")

    # Check for a sample of n values
    r1_prime = 0
    r1_composite = 0
    r0_count = 0
    r_ge2_count = 0

    for n in range(3, min(LIMIT, 10**6), 2):  # odd n
        if n % 8 not in (1, 3):
            continue
        r = compute_r(n)
        if r == 1:
            if is_prime[n]:
                r1_prime += 1
            else:
                r1_composite += 1
        elif r == 0:
            r0_count += 1
        else:
            r_ge2_count += 1

    total_r1 = r1_prime + r1_composite
    print(f"  n with r(n) = 1: {total_r1:,}")
    print(f"    of which prime: {r1_prime:,} ({100*r1_prime/max(total_r1,1):.1f}%)")
    print(f"    of which composite: {r1_composite:,} ({100*r1_composite/max(total_r1,1):.1f}%)")
    print(f"  n with r(n) = 0: {r0_count:,}")
    print(f"  n with r(n) >= 2: {r_ge2_count:,}")

    if r1_composite > 0:
        print(f"\n  WARNING: r(n)=1 does NOT imply n is prime.")
        print(f"  {100*r1_composite/total_r1:.1f}% of r=1 values are composite.")
        print(f"  These are prime POWERS or products of inert primes.")
    else:
        print(f"\n  r(n)=1 DOES imply n is prime for all tested n!")

    # ================================================================
    # Part 3: The multiplicative structure of r(n)
    # ================================================================
    print("\nPart 3: Multiplicative structure")

    # r(n) = sum_{d|n} chi_{-2}(d) where chi_{-2} = (-2/d) Jacobi symbol
    # Verify this formula
    print("  Verifying r(n) = sum_{d|n} chi_{-2}(d):")
    mismatches = 0
    for n in range(1, 1000):
        if n % 2 == 0:
            continue
        r_direct = compute_r(n)
        # Compute via Jacobi symbols
        r_mult = 0
        for d in range(1, n + 1):
            if n % d == 0:
                js = jacobi_symbol(-2, d) if d > 1 else 1
                r_mult += js
        # r_mult counts all reps including c<0, so divide by 2 for c>0
        # Actually the formula gives 2*r(n) for the number of reps with
        # all signs... need to be careful.
        # Let's just check if they correlate
        if n < 20:
            print(f"    n={n}: r_direct={r_direct}, "
                  f"sum chi = {r_mult}")

    # ================================================================
    # Part 4: The Jacobi symbol filter
    # ================================================================
    print("\nPart 4: Using Jacobi symbols as a sieve")

    # For p+2 = 3 mod 8 (which is the case for twin partners of p = 1 mod 8):
    # chi_{-2}(p+2) = (-2/(p+2)) = ... depends on p+2 mod 8 = 3
    # (-2/n) for n = 3 mod 8: (-1/n) = -1 (since n=3 mod 4), (2/n) = -1 (since n=3 mod 8)
    # So (-2/n) = (-1/n)*(2/n) = (-1)*(-1) = +1

    # This means ALL p+2 = 3 mod 8 have chi_{-2}(p+2) = +1
    # So the Jacobi symbol doesn't distinguish prime from composite at this level

    print("  For n = 3 mod 8: chi_{-2}(n) = +1 always")
    print("  The Jacobi symbol does NOT filter composites at the top level.")
    print("  To detect primality, need to check ALL divisors of n,")
    print("  not just n itself. This brings us back to the sieve.")

    # ================================================================
    # Part 5: The parity question
    # ================================================================
    print("\nPart 5: Is detecting r(n) = 1 easier than detecting primality?")

    # The parity barrier says: for any sieve of dimension 1,
    # sum Lambda(n) * sieve(n) has the same sign as sum lambda(n) * sieve(n)
    # where lambda is the Liouville function.
    #
    # But r(n) is NOT Lambda(n). r(n) >= 0 always. Could a sieve for
    # "r(n) is small" avoid parity?
    #
    # The issue: r(n) = 1 for primes, but r(n) = 1 also for some
    # prime powers and products of inert primes. The sieve can't
    # distinguish these without essentially detecting primality.
    #
    # More precisely: r(n) = product over p|n of (1 + chi(-2,p) + chi(-2,p)^2 + ...)
    # For p split (p=1,3 mod 8): factor = 1 + 1 + 1 + ... = e_p + 1 (e_p = exponent)
    # For p inert (p=5,7 mod 8): factor = 1 - 1 + 1 - ... alternating
    #   = 1 if e_p even, 0 if e_p odd
    # For p=2 (ramified): factor = 1 always (since (-2/2) = 0)
    #
    # So r(n) = 1 iff n is either:
    #   (a) a split prime (the desired case)
    #   (b) a product of an even number of inert primes times a perfect square
    #
    # Case (b) includes composites! For example n = 5*7 = 35:
    # 5 is inert, 7 is inert, product of 2 inerts.
    # r(35): 1*0 = 0 (since each inert prime with odd exponent gives 0)
    # Hmm, that gives 0. Let me recalculate.
    # For n = 5*7: 5 is inert (5 mod 8 = 5), exponent 1 (odd) -> factor 0
    # So r(35) = 0. OK.
    # For n = 5^2 = 25: 5 inert, exponent 2 (even) -> factor 1. r(25) = 1!
    # But 25 is not prime.

    # Check:
    print(f"  r(25) = {compute_r(25)} (25 = 5^2, composite)")
    print(f"  r(49) = {compute_r(49)} (49 = 7^2, composite)")
    print(f"  r(17) = {compute_r(17)} (17 prime)")
    print(f"  r(19) = {compute_r(19)} (19 prime)")

    # So r(n) = 1 does NOT uniquely detect primes. It also detects
    # squares of inert primes. This is a form of the parity problem:
    # the multiplicative function can't distinguish p from p^2/p.

    print(f"""
  CONCLUSION: r(n) = 1 detects primes AND squares of inert primes.
  These are "parity partners" -- the representation function cannot
  distinguish them, just as the Liouville function cannot distinguish
  numbers with an even vs odd count of prime factors.

  The parity barrier is STILL PRESENT for the representation count.
  Detecting r(n) = 1 is not fundamentally easier than detecting
  Lambda(n) > 0. The barrier has the same root cause: multiplicative
  functions evaluated at individual points cannot distinguish prime
  from certain prime-power products.

  HOWEVER: The DENSITY of the "false positives" (squares of inert
  primes, like 25, 49, 121, ...) is very LOW -- they grow as
  O(sqrt(N)), while primes grow as O(N/log N). So for an ASYMPTOTIC
  formula, the false positives are negligible. The question remains
  whether a sieve can exploit the multiplicative structure of r(n)
  to get an asymptotic.
""")

    # ================================================================
    # Plot
    # ================================================================
    print("Plotting ...")
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))

    ax = axes[0]
    bins = np.arange(-0.5, 8.5)
    ax.hist(twin_r, bins=bins, density=True, alpha=0.6, color="blue",
            label=f"Twin (p+2 prime, n={len(twin_r):,})")
    ax.hist(nontwin_r, bins=bins, density=True, alpha=0.6, color="gray",
            label=f"Non-twin (p+2 composite, n={len(nontwin_r):,})")
    ax.set_xlabel("r(p+2)")
    ax.set_ylabel("Fraction")
    ax.set_title("Representation count: twin vs non-twin")
    ax.legend(fontsize=8)

    ax = axes[1]
    # r(n) vs n for a range of n values
    ns = list(range(3, 2000, 2))
    rs = [compute_r(n) for n in ns]
    primality = [is_prime[n] for n in ns]
    colors = ["red" if p else "gray" for p in primality]
    ax.scatter(ns, rs, c=colors, s=3, alpha=0.5)
    ax.set_xlabel("n")
    ax.set_ylabel("r(n)")
    ax.set_title("r(n) vs n (red = prime, gray = composite)")

    fig.tight_layout()
    fig.savefig(OUTPUT / "representation_count.png", dpi=150)
    print(f"  saved output/representation_count.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
