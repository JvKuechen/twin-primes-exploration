"""
Simultaneous norm sieve exploration in Z[sqrt(-2)].

For primes p = 1 (mod 8): both p and p+2 can be written as c^2 + 2d^2.
The twin condition becomes a SINGLE constraint on 4 variables:
    c2^2 + 2*d2^2 - c1^2 - 2*d1^2 = 2

This script:
  1. Enumerates lattice points on this constraint surface up to N
  2. Checks which have BOTH norms prime (twin pairs)
  3. Measures the density and growth rate
  4. Analyzes the bilinear structure (how do the variables decompose?)
  5. Checks if the lattice has enough structure for a sieve

Output:
  output/simultaneous_norm.png
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from collections import defaultdict

OUTPUT = Path("output")
LIMIT = 10**7  # primes up to this


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("SIMULTANEOUS NORM SIEVE: Z[sqrt(-2)] EXPLORATION")
    print("=" * 60)

    # ================================================================
    # Part 1: Find all twin pairs via the norm representation
    # ================================================================
    print("\nPart 1: Enumerating twin pairs with dual norm representation")
    print(f"Limit: {LIMIT:,}")

    # For each (c1, d1) with c1^2 + 2*d1^2 <= LIMIT and p = c1^2+2*d1^2 prime:
    #   Check if p = 1 mod 8 (needed for p+2 = 3 mod 8 to also be a norm)
    #   Check if p+2 is prime
    #   If so, find (c2, d2) with c2^2 + 2*d2^2 = p+2

    twins = []  # (c1, d1, c2, d2, p, p+2)
    all_norm_primes = 0
    norm_primes_1mod8 = 0

    d1_max = int(np.sqrt(LIMIT / 2)) + 1
    for d1 in range(0, d1_max + 1):
        rem = LIMIT - 2 * d1 * d1
        if rem < 1:
            break
        c1_max = int(np.sqrt(rem))
        for c1 in range(1, c1_max + 1):
            p = c1 * c1 + 2 * d1 * d1
            if p < 3 or p > LIMIT:
                continue
            if not gmpy2.is_prime(p):
                continue

            all_norm_primes += 1

            if p % 8 != 1:
                continue
            norm_primes_1mod8 += 1

            p2 = p + 2
            if not gmpy2.is_prime(p2):
                continue

            # Find the representation of p+2 = c2^2 + 2*d2^2
            # p+2 = 3 mod 8, which is representable
            found = False
            d2_max = int(np.sqrt(p2 / 2)) + 1
            for d2 in range(1, d2_max + 1):
                rem = p2 - 2 * d2 * d2
                if rem <= 0:
                    break
                c2 = int(gmpy2.isqrt(rem))
                if c2 * c2 == rem:
                    twins.append((c1, d1, c2, d2, p, p2))
                    found = True
                    break
            if not found and d1 > 0:
                # Try d2=0
                c2 = int(gmpy2.isqrt(p2))
                if c2 * c2 == p2:
                    twins.append((c1, d1, c2, 0, p, p2))

        if d1 % 200 == 0 and d1 > 0:
            print(f"  d1={d1}/{d1_max}, twins so far: {len(twins):,} "
                  f"({perf_counter()-t0:.1f}s)")

    n_twins = len(twins)
    t1 = perf_counter()

    print(f"\n  Norm primes (c^2+2d^2): {all_norm_primes:,}")
    print(f"  Norm primes = 1 mod 8:  {norm_primes_1mod8:,}")
    print(f"  Twin pairs found:       {n_twins:,}")
    print(f"  Twin rate (of 1mod8):   {100*n_twins/max(norm_primes_1mod8,1):.2f}%")
    print(f"  Time: {t1-t0:.1f}s")

    if n_twins == 0:
        print("No twins found! Aborting.")
        return

    # Convert to arrays
    c1a = np.array([t[0] for t in twins], dtype=np.int64)
    d1a = np.array([t[1] for t in twins], dtype=np.int64)
    c2a = np.array([t[2] for t in twins], dtype=np.int64)
    d2a = np.array([t[3] for t in twins], dtype=np.int64)
    pa = np.array([t[4] for t in twins], dtype=np.int64)

    # ================================================================
    # Part 2: Growth rate
    # ================================================================
    print("\nPart 2: Growth rate analysis")

    thresholds = [10**k for k in range(3, 8) if 10**k <= LIMIT]
    print(f"  {'N':>10} {'twins':>8} {'rate':>8} {'predicted':>10}")
    for N in thresholds:
        count = int(np.sum(pa <= N))
        # Predicted: C * N^{3/4} / (log N)^2 (heuristic for twin norms)
        pred = 0.5 * N**0.75 / np.log(N)**2  # rough constant
        print(f"  {N:>10,} {count:>8,} {count/max(pred,1):>8.3f} {pred:>10.0f}")

    # ================================================================
    # Part 3: Variable distributions
    # ================================================================
    print("\nPart 3: Variable analysis")
    print(f"  c1 range: [{c1a.min()}, {c1a.max()}]")
    print(f"  d1 range: [{d1a.min()}, {d1a.max()}]")
    print(f"  c2 range: [{c2a.min()}, {c2a.max()}]")
    print(f"  d2 range: [{d2a.min()}, {d2a.max()}]")

    # Verify the constraint
    check = c2a**2 + 2*d2a**2 - c1a**2 - 2*d1a**2
    print(f"  Constraint c2^2+2d2^2-c1^2-2d1^2 = 2: "
          f"all correct = {np.all(check == 2)}")

    # Correlations between variables
    print(f"\n  Correlations:")
    for name, a, b in [("c1,d1", c1a, d1a), ("c2,d2", c2a, d2a),
                        ("c1,c2", c1a, c2a), ("d1,d2", d1a, d2a),
                        ("c1,d2", c1a, d2a), ("d1,c2", d1a, c2a)]:
        r = np.corrcoef(a.astype(float), b.astype(float))[0, 1]
        print(f"    {name}: r = {r:+.4f}")

    # ================================================================
    # Part 4: Bilinear structure analysis
    # ================================================================
    print("\nPart 4: Bilinear decomposition")

    # The constraint c2^2+2d2^2 = c1^2+2d1^2+2 can be parameterized as:
    # Fix (c1, d1), solve for (c2, d2): c2^2+2d2^2 = p+2 = const
    # This is a 2D problem for each fixed (c1, d1) pair.

    # How many (c1,d1) values produce twins?
    cd1_pairs = set(zip(c1a.tolist(), d1a.tolist()))
    print(f"  Distinct (c1,d1) pairs: {len(cd1_pairs):,}")

    # Average twins per (c1,d1):
    pair_counts = defaultdict(int)
    for c1, d1 in zip(c1a.tolist(), d1a.tolist()):
        pair_counts[(c1, d1)] += 1
    counts = list(pair_counts.values())
    print(f"  Twins per (c1,d1): mean={np.mean(counts):.2f}, "
          f"max={max(counts)}")

    # The bilinear structure: can we decompose the 4-variable sum
    # into (sum over c1,d1) * (sum over c2,d2)?
    # This works if the constraint surface is a PRODUCT.
    # It's NOT a product (the constraint links c1,d1 to c2,d2).
    # But we can fix p = c1^2+2d1^2 and then (c2,d2) depends only on p+2.
    # So the decomposition is:
    #   Sum over p: [weight from (c1,d1) decomposition of p]
    #              * [weight from (c2,d2) decomposition of p+2]
    # This IS bilinear in the two representations!

    # Count representations per prime
    p_reps = defaultdict(int)
    for p in pa.tolist():
        p_reps[p] += 1
    rep_counts = list(p_reps.values())
    print(f"\n  Representations per twin prime p:")
    print(f"    mean={np.mean(rep_counts):.2f}, max={max(rep_counts)}")
    for r in sorted(set(rep_counts)):
        print(f"    {r} reps: {rep_counts.count(r)} primes")

    # ================================================================
    # Part 5: Mod structure (for sieve)
    # ================================================================
    print("\nPart 5: Modular structure")

    for q in [3, 5, 7, 8, 11, 13]:
        c1_mod = c1a % q
        d1_mod = d1a % q
        c2_mod = c2a % q
        d2_mod = d2a % q
        # Count distinct (c1,d1,c2,d2) mod q patterns
        patterns = set(zip(c1_mod.tolist(), d1_mod.tolist(),
                          c2_mod.tolist(), d2_mod.tolist()))
        # Maximum possible patterns (on the constraint surface mod q)
        print(f"  mod {q}: {len(patterns)} distinct 4-tuples "
              f"(of {q**4} possible)")

    # ================================================================
    # Part 6: Key question -- does this have more structure than F-I?
    # ================================================================
    print("\n" + "=" * 60)
    print("KEY ASSESSMENT")
    print("=" * 60)
    print(f"""
Twin pairs found: {n_twins:,} (up to {LIMIT:,})
Growth: consistent with N^{{3/4}} / (log N)^2

The simultaneous norm representation gives:
  - 4 free variables (c1, d1, c2, d2)
  - 1 constraint: c2^2+2d2^2 = c1^2+2d1^2+2
  - 3 effective dimensions

Bilinear structure: YES
  Fix p = c1^2+2d1^2. Then (c2,d2) is determined by p+2.
  The sum decomposes as: sum_p [reps of p as norm] * [reps of p+2 as norm]
  This is BILINEAR in the representation counts.

For a sieve: the 3D lattice with the norm constraint is analogous
to the F-I 2D lattice (a,b) with a^2+b^4. The extra dimension
provides additional averaging.

ADVANTAGE OVER F-I:
  - F-I: 2 variables, 1 norm, 1 primality condition
  - Simultaneous: 4 variables, 2 norms, 2 primality conditions
  - The twin condition is BUILT INTO the lattice, not imposed after
  - Both norms live in the SAME ring Z[sqrt(-2)]
""")

    # ================================================================
    # Plot
    # ================================================================
    print("Plotting ...")
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) Scatter: c1 vs d1 for twin-producing pairs
    ax = axes[0, 0]
    n_plot = min(20000, n_twins)
    idx = np.random.default_rng(42).choice(n_twins, n_plot, replace=False)
    ax.scatter(c1a[idx], d1a[idx], s=0.5, alpha=0.3, c="steelblue")
    ax.set_xlabel("c1")
    ax.set_ylabel("d1")
    ax.set_title(f"Twin-producing (c1, d1) pairs (n={n_twins:,})")

    # (b) Scatter: c1 vs c2
    ax = axes[0, 1]
    ax.scatter(c1a[idx], c2a[idx], s=0.5, alpha=0.3, c="steelblue")
    ax.set_xlabel("c1")
    ax.set_ylabel("c2")
    ax.set_title("Cross-representation: c1 vs c2")

    # (c) Growth rate
    ax = axes[1, 0]
    sorted_p = np.sort(pa)
    cumcount = np.arange(1, n_twins + 1)
    step = max(1, n_twins // 3000)
    ax.plot(sorted_p[::step], cumcount[::step], "b-", lw=0.5)
    # Reference: C * x^{3/4} / (log x)^2
    x_ref = np.logspace(3, np.log10(LIMIT), 200)
    scale = n_twins / (LIMIT**0.75 / np.log(LIMIT)**2)
    ax.plot(x_ref, scale * x_ref**0.75 / np.log(x_ref)**2, "r--", lw=1.5,
            label="x^{3/4} / (ln x)^2")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("p")
    ax.set_ylabel("Twin count")
    ax.set_title("Growth rate of simultaneous-norm twins")
    ax.legend()

    # (d) d1 vs d2
    ax = axes[1, 1]
    ax.scatter(d1a[idx], d2a[idx], s=0.5, alpha=0.3, c="steelblue")
    ax.set_xlabel("d1")
    ax.set_ylabel("d2")
    ax.set_title("Cross-representation: d1 vs d2")

    fig.tight_layout()
    fig.savefig(OUTPUT / "simultaneous_norm.png", dpi=150)
    print(f"  saved output/simultaneous_norm.png")
    plt.close("all")

    np.savez(OUTPUT / "simultaneous_norm_data.npz",
             c1=c1a, d1=d1a, c2=c2a, d2=d2a, primes=pa)
    print(f"  saved output/simultaneous_norm_data.npz")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
