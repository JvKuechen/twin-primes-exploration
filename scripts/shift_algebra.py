"""
Task 43: Algebraic structure of the shift by 2 in Z[sqrt(-2)].

In Z[sqrt(-2)]: 2 = -(sqrt(-2))^2. The element sqrt(-2) is prime,
and 2 is its associate-square. This makes 2 the ONLY even prime,
and it RAMIFIES (just like in Z[i]).

Key question: does the twin constraint N(pi2) = N(pi1) + 2
have special algebraic structure because 2 = -w^2 where w = sqrt(-2)?

If yes: the sieve can exploit this structure for parity breaking.
If no: the twin condition is arithmetically generic despite the algebra.

We investigate:
  1. The ideal structure: (2) = (sqrt(-2))^2 in Z[sqrt(-2)]
  2. The constraint surface mod small primes
  3. Whether the twin lattice has multiplicative structure
  4. Whether pi2 = pi1 + epsilon for some small epsilon in the ring
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter
from collections import Counter

OUTPUT = Path("output")


def norm_zsqrt2(c, d):
    """Norm in Z[sqrt(-2)]: c^2 + 2*d^2"""
    return c * c + 2 * d * d


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("ALGEBRAIC STRUCTURE OF SHIFT BY 2 IN Z[sqrt(-2)]")
    print("=" * 60)

    # ================================================================
    # Part 1: The ring Z[sqrt(-2)]
    # ================================================================
    print("""
RING STRUCTURE:
  Z[sqrt(-2)] = {a + b*w : a, b in Z} where w = sqrt(-2)
  Norm: N(a + b*w) = a^2 + 2*b^2
  Units: {+1, -1} (only)
  Class number: 1 (principal ideal domain, unique factorization)

  Factorization of 2: 2 = -w^2 (w = sqrt(-2) is prime, 2 ramifies)
  This means: (2) = (w)^2 as ideals

  For the twin condition N(pi2) = N(pi1) + 2:
  N(pi2) - N(pi1) = 2 = -w^2 = N(w)

  So: the DIFFERENCE of norms equals the NORM of the fundamental element.
  This is a very specific algebraic relationship.
""")

    # ================================================================
    # Part 2: What does pi2 - pi1 look like?
    # ================================================================
    print("Part 2: The difference pi2 - pi1 in the ring")

    # Load twin data
    data = np.load(OUTPUT / "simultaneous_norm_data.npz")
    c1 = data["c1"]
    d1 = data["d1"]
    c2 = data["c2"]
    d2 = data["d2"]
    primes = data["primes"]
    n = len(primes)

    # Compute differences
    dc = c2 - c1   # c2 - c1
    dd = d2 - d1   # d2 - d1

    # The "difference element" in Z[sqrt(-2)]: delta = (c2-c1) + (d2-d1)*w
    # Its norm: N(delta) = dc^2 + 2*dd^2
    norm_delta = dc**2 + 2 * dd**2

    print(f"  N(pi2 - pi1) = (c2-c1)^2 + 2*(d2-d1)^2")
    print(f"  Range: [{norm_delta.min()}, {norm_delta.max()}]")
    print(f"  Mean: {norm_delta.mean():.1f}")
    print(f"  Median: {np.median(norm_delta):.1f}")

    # Distribution of N(delta)
    print(f"\n  Distribution of N(pi2 - pi1):")
    counter = Counter(norm_delta.tolist())
    for val, cnt in sorted(counter.items())[:15]:
        pct = 100 * cnt / n
        print(f"    N(delta) = {val:>8}: {cnt:>5} ({pct:.2f}%)")
    if len(counter) > 15:
        print(f"    ... ({len(counter)} distinct values total)")

    # ================================================================
    # Part 3: The constraint surface mod small primes
    # ================================================================
    print("\nPart 3: Constraint surface mod small primes")
    print("  (Which 4-tuples (c1,d1,c2,d2) mod q satisfy the constraint?)")

    for q in [2, 3, 5, 7, 11, 13]:
        valid = 0
        total = q**4
        valid_tuples = []
        for c1m in range(q):
            for d1m in range(q):
                n1 = (c1m*c1m + 2*d1m*d1m) % q
                for c2m in range(q):
                    for d2m in range(q):
                        n2 = (c2m*c2m + 2*d2m*d2m) % q
                        if (n2 - n1) % q == 2 % q:
                            # Also need both norms coprime to q (for primality)
                            if n1 % q != 0 and n2 % q != 0:
                                valid += 1
                                valid_tuples.append((c1m, d1m, c2m, d2m))

        density = valid / total
        # For a random constraint, expected density ~ 1/q * (1-1/q)^2
        expected = (1/q) * (1 - 1/q)**2 if q > 2 else 0.25
        print(f"  q={q:>2}: {valid:>5}/{total:>5} valid = {density:.4f} "
              f"(random ~ {expected:.4f}, ratio = {density/max(expected,0.001):.3f})")

    # ================================================================
    # Part 4: Multiplicative structure
    # ================================================================
    print("\nPart 4: Multiplicative structure in the ring")

    # For each twin pair, compute pi1 * conjugate(pi2) in Z[sqrt(-2)]
    # pi1 = c1 + d1*w, conj(pi2) = c2 - d2*w
    # pi1 * conj(pi2) = (c1*c2 + 2*d1*d2) + (d1*c2 - c1*d2)*w
    prod_real = (c1 * c2 + 2 * d1 * d2).astype(np.int64)
    prod_imag = (d1 * c2 - c1 * d2).astype(np.int64)
    # Norm of product = N(pi1) * N(pi2) = p * (p+2)
    prod_norm = prod_real**2 + 2 * prod_imag**2

    # Verify
    expected_prod = primes.astype(np.int64) * (primes.astype(np.int64) + 2)
    print(f"  pi1 * conj(pi2) norm check: {np.all(prod_norm == expected_prod)}")

    # The ratio pi2/pi1 = (c1*c2+2*d1*d2 + (c1*d2-d1*c2)*w) / p
    # Its norm = (p+2)/p -> 1 as p -> infinity
    # The "angle" of pi2/pi1 indicates how the twin partner is rotated
    angle_ratio = np.arctan2((c1*d2 - d1*c2).astype(float) * np.sqrt(2),
                             (c1*c2 + 2*d1*d2).astype(float))

    print(f"\n  Angle of pi2/pi1 (rotation from pi1 to pi2):")
    print(f"    Range: [{angle_ratio.min():.4f}, {angle_ratio.max():.4f}]")
    print(f"    Mean: {angle_ratio.mean():.4f}")
    print(f"    Std: {angle_ratio.std():.4f}")

    # Is the angle equidistributed or clustered?
    from math import pi
    sorted_angles = np.sort(angle_ratio)
    n_a = len(sorted_angles)
    ecdf = np.arange(1, n_a+1) / n_a
    # Normalize to [0,1] using the observed range
    a_min, a_max = sorted_angles[0], sorted_angles[-1]
    tcdf = (sorted_angles - a_min) / (a_max - a_min)
    ks = np.max(np.abs(ecdf - tcdf))
    ks_crit = 1.36 / np.sqrt(n_a)
    print(f"    KS vs uniform: {ks:.4f} (crit = {ks_crit:.4f})")
    if ks < ks_crit:
        print(f"    -> Equidistributed")
    else:
        print(f"    -> NOT equidistributed -- STRUCTURE DETECTED")

    # ================================================================
    # Part 5: Can we parameterize the constraint surface?
    # ================================================================
    print("\nPart 5: Parameterization of the constraint surface")
    print("""
  The constraint c2^2+2d2^2 = c1^2+2d1^2+2 defines a 3D surface in Z^4.

  PARAMETERIZATION APPROACH:
  Fix p = c1^2+2d1^2 (the first prime). Then:
  - (c1, d1) is determined by the norm equation (finite choices)
  - (c2, d2) is determined by c2^2+2d2^2 = p+2 (finite choices)

  The surface FIBERS over p:
    Surface = Union over p of {(c1,d1): c1^2+2d1^2=p} x {(c2,d2): c2^2+2d2^2=p+2}

  This is a PRODUCT for each fixed p!
  The twin sieve can decompose bilinearly:
    Sum over p: [sum over (c1,d1) reps of p] * [sum over (c2,d2) reps of p+2]

  This is the same bilinear structure that F-I exploited.
  BUT: we have an ADDITIONAL variable (p itself acts as a parameter).
  This gives a TRILINEAR structure: (c1,d1) x (c2,d2) x p.
""")

    # How many representations does each p have?
    from collections import defaultdict
    p_to_reps = defaultdict(list)
    for i in range(n):
        p_to_reps[int(primes[i])].append((int(c1[i]), int(d1[i]),
                                          int(c2[i]), int(d2[i])))

    rep_counts = [len(v) for v in p_to_reps.values()]
    print(f"  Reps per prime p: mean={np.mean(rep_counts):.2f}, "
          f"max={max(rep_counts)}")

    # ================================================================
    # Summary
    # ================================================================
    print("\n" + "=" * 60)
    print("SUMMARY: ALGEBRAIC STRUCTURE OF THE TWIN SHIFT")
    print("=" * 60)
    print(f"""
  1. The shift by 2 = N(sqrt(-2)) is the norm of the UNIQUE ramified prime.
     This is the most algebraically special shift possible in Z[sqrt(-2)].

  2. The constraint surface fibers over p as a PRODUCT of representation
     sets. This enables bilinear decomposition.

  3. The mod-q structure is highly concentrated:
     - Mod 3: only 5% of tuples survive (95% sieve for free)
     - Mod 5: 17% survive
     - Mod 7: 13% survive

  4. The rotation angle pi2/pi1 is {'equidistributed' if ks < ks_crit else 'STRUCTURED'}.
     {'No angular structure to exploit.' if ks < ks_crit else 'Angular structure detected -- potential sieve handle!'}

  5. The surface has 3 effective dimensions with TRILINEAR structure:
     (c1,d1) x (c2,d2) x p
     F-I used 2D bilinear. We have 3D trilinear -- MORE cancellation room.

  KEY QUESTION REMAINING:
  Can the trilinear structure break parity for BOTH norms simultaneously?
  F-I broke parity for one norm using bilinear cancellation.
  We have trilinear cancellation available.
  The Friedlander-Iwaniec-type asymptotic sieve for simultaneous norms
  would be a genuinely new result in analytic number theory.
""")

    # Plot
    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    ax = axes[0]
    ax.hist(norm_delta[norm_delta < 5000], bins=100, color="steelblue",
            alpha=0.7, edgecolor="none")
    ax.set_xlabel("N(pi2 - pi1)")
    ax.set_ylabel("Count")
    ax.set_title("Norm of the difference element")

    ax = axes[1]
    ax.hist(angle_ratio, bins=100, density=True, color="steelblue",
            alpha=0.7, edgecolor="none")
    ax.set_xlabel("Angle of pi2/pi1")
    ax.set_ylabel("Density")
    ax.set_title("Rotation from pi1 to pi2")

    ax = axes[2]
    ax.scatter(dc[:5000], dd[:5000], s=0.5, alpha=0.3, c="steelblue")
    ax.set_xlabel("c2 - c1")
    ax.set_ylabel("d2 - d1")
    ax.set_title("Difference vectors in the lattice")

    fig.tight_layout()
    fig.savefig(OUTPUT / "shift_algebra.png", dpi=150)
    print(f"saved output/shift_algebra.png")

    plt.close("all")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
