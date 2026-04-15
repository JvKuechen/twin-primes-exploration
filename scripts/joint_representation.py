"""
Gnome 2+4: Joint representation counts from multiple rings.

r1(n) = #{c^2 + 2d^2 = n}  (Z[sqrt(-2)])
r2(n) = #{a^2 + b^2 = n}    (Z[i])

For primes:
  p = 1 mod 8: r1 = 1 AND r2 = 1 (splits in both rings)
  p = 3 mod 8: r1 = 1, r2 = 0 (splits in Z[sqrt(-2)] only)
  p = 5 mod 8: r1 = 0, r2 = 1 (splits in Z[i] only)
  p = 7 mod 8: r1 = 0, r2 = 0 (inert in both)

For composites: r1 and r2 can take various values.

Question: does the JOINT (r1, r2) classify numbers more sharply
than either alone? Specifically: among numbers with r1 = 1 AND r2 = 1,
what fraction are prime? Better than 89%?

If yes: the two rings together provide a sharper prime detector,
and the "extra dimension" gnome has teeth.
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


def compute_r1(limit):
    """r1(n) = #{c^2+2d^2 = n, c>0, d>=0}"""
    r = np.zeros(limit, dtype=np.int32)
    d_max = int(np.sqrt(limit / 2)) + 1
    for d in range(0, d_max + 1):
        c_max = int(np.sqrt(max(0, limit - 1 - 2*d*d)))
        for c in range(1, c_max + 1):
            n = c*c + 2*d*d
            if n < limit:
                r[n] += 1
    return r


def compute_r2(limit):
    """r2(n) = #{a^2+b^2 = n, a>0, b>=0}"""
    r = np.zeros(limit, dtype=np.int32)
    b_max = int(np.sqrt(limit)) + 1
    for b in range(0, b_max + 1):
        a_max = int(np.sqrt(max(0, limit - 1 - b*b)))
        for a in range(1, a_max + 1):
            n = a*a + b*b
            if n < limit:
                r[n] += 1
    return r


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print("=" * 60)
    print("JOINT REPRESENTATION: TWO RINGS AS EXTRA DIMENSION")
    print("=" * 60)

    is_prime = sieve_primes(LIMIT)
    r1 = compute_r1(LIMIT)
    r2 = compute_r2(LIMIT)

    print(f"Computed r1 (Z[sqrt(-2)]) and r2 (Z[i]) up to {LIMIT:,}")

    # ================================================================
    # Part 1: Single-ring accuracy
    # ================================================================
    print("\nPart 1: Single-ring prime detection accuracy")

    for name, r in [("r1 (Z[sqrt(-2)])", r1), ("r2 (Z[i])", r2)]:
        mask_r1 = r == 1
        n_r1 = mask_r1.sum()
        n_prime_in_r1 = (mask_r1 & is_prime[:LIMIT]).sum()
        accuracy = n_prime_in_r1 / max(n_r1, 1)
        print(f"  {name}: r=1 count = {n_r1:,}, "
              f"prime = {n_prime_in_r1:,}, accuracy = {100*accuracy:.2f}%")

    # ================================================================
    # Part 2: Joint accuracy
    # ================================================================
    print("\nPart 2: Joint (r1, r2) prime detection")

    # All combinations of (r1, r2) values
    print(f"\n  {'r1':>4} {'r2':>4} {'count':>8} {'prime':>8} {'accuracy':>10}")
    for rv1 in range(0, 4):
        for rv2 in range(0, 4):
            mask = (r1[:LIMIT] == rv1) & (r2[:LIMIT] == rv2)
            cnt = mask.sum()
            if cnt < 10:
                continue
            prime_cnt = (mask & is_prime[:LIMIT]).sum()
            acc = prime_cnt / max(cnt, 1)
            marker = ""
            if rv1 == 1 and rv2 == 1:
                marker = " <-- BOTH RINGS SAY PRIME"
            elif rv1 == 1 and rv2 == 0:
                marker = " <-- Z[sqrt(-2)] only"
            elif rv1 == 0 and rv2 == 1:
                marker = " <-- Z[i] only"
            print(f"  {rv1:>4} {rv2:>4} {cnt:>8,} {prime_cnt:>8,} "
                  f"{100*acc:>9.2f}%{marker}")

    # The key test: (r1=1, r2=1) should be nearly all primes
    # because a number must be 1 mod 8 to split in BOTH rings,
    # and the false positives (squares of inert primes) are inert
    # in at least one ring.
    joint_mask = (r1[:LIMIT] == 1) & (r2[:LIMIT] == 1)
    joint_count = joint_mask.sum()
    joint_prime = (joint_mask & is_prime[:LIMIT]).sum()
    joint_acc = joint_prime / max(joint_count, 1)

    print(f"\n  JOINT (r1=1 AND r2=1):")
    print(f"    Count: {joint_count:,}")
    print(f"    Prime: {joint_prime:,}")
    print(f"    Accuracy: {100*joint_acc:.2f}%")

    # Compare with single-ring
    r1_only = (r1[:LIMIT] == 1)
    r1_acc = (r1_only & is_prime[:LIMIT]).sum() / max(r1_only.sum(), 1)
    print(f"    vs r1 alone: {100*r1_acc:.2f}%")
    print(f"    Improvement: {100*(joint_acc - r1_acc)/r1_acc:+.2f}%")

    # ================================================================
    # Part 3: What are the false positives?
    # ================================================================
    print("\nPart 3: False positives in joint detector")

    fp_mask = joint_mask & (~is_prime[:LIMIT])
    fp_indices = np.where(fp_mask)[0]
    print(f"  False positives (r1=1 AND r2=1, not prime): {len(fp_indices)}")

    if len(fp_indices) > 0:
        print(f"  First 20 false positives:")
        for n in fp_indices[:20]:
            n = int(n)
            # Factor it
            factors = []
            temp = n
            for p in range(2, min(int(temp**0.5) + 2, 10000)):
                while temp % p == 0:
                    factors.append(p)
                    temp //= p
            if temp > 1:
                factors.append(temp)
            print(f"    n={n}: {' * '.join(map(str, factors))} "
                  f"(n mod 8 = {n%8})")

    # ================================================================
    # Part 4: Can we add a THIRD ring?
    # ================================================================
    print("\nPart 4: Adding a third ring")

    # Z[sqrt(-3)] (Eisenstein integers): norm = a^2 + 3b^2... actually
    # Z[sqrt(-3)] has class number > 1. Use Z[(1+sqrt(-3))/2] instead.
    # Norm: a^2 + ab + b^2 = a^2 + 3*(b/2)^2 when b even... complicated.

    # Simpler: Z[sqrt(-7)]: norm = a^2 + 7b^2. Class number 1.
    # p splits in Z[sqrt(-7)] iff p = 1,2,4 mod 7 (QR mod 7)

    # Compute r3(n) = #{a^2 + 7b^2 = n}
    r3 = np.zeros(LIMIT, dtype=np.int32)
    b_max = int(np.sqrt(LIMIT / 7)) + 1
    for b in range(0, b_max + 1):
        a_max = int(np.sqrt(max(0, LIMIT - 1 - 7*b*b)))
        for a in range(1, a_max + 1):
            n = a*a + 7*b*b
            if n < LIMIT:
                r3[n] += 1

    triple_mask = (r1[:LIMIT] == 1) & (r2[:LIMIT] == 1) & (r3[:LIMIT] == 1)
    triple_count = triple_mask.sum()
    triple_prime = (triple_mask & is_prime[:LIMIT]).sum()
    triple_acc = triple_prime / max(triple_count, 1)

    print(f"  TRIPLE (r1=1 AND r2=1 AND r3=1):")
    print(f"    Count: {triple_count:,}")
    print(f"    Prime: {triple_prime:,}")
    print(f"    Accuracy: {100*triple_acc:.2f}%")
    print(f"    vs joint (2 rings): {100*joint_acc:.2f}%")
    print(f"    vs single (1 ring): {100*r1_acc:.2f}%")

    # What are the triple false positives?
    tfp_mask = triple_mask & (~is_prime[:LIMIT])
    tfp_indices = np.where(tfp_mask)[0]
    print(f"    False positives: {len(tfp_indices)}")
    if len(tfp_indices) > 0:
        print(f"    First 10:")
        for n in tfp_indices[:10]:
            n = int(n)
            factors = []
            temp = n
            for p in range(2, min(int(temp**0.5) + 2, 10000)):
                while temp % p == 0:
                    factors.append(p)
                    temp //= p
            if temp > 1:
                factors.append(temp)
            print(f"      n={n}: {' * '.join(map(str, factors))}")

    # ================================================================
    # Summary
    # ================================================================
    print(f"\n" + "=" * 60)
    print("RESULTS")
    print("=" * 60)
    print(f"""
  Prime detection accuracy:
    1 ring  (Z[sqrt(-2)] only):     {100*r1_acc:.2f}%
    2 rings (+ Z[i]):               {100*joint_acc:.2f}%
    3 rings (+ Z[sqrt(-7)]):        {100*triple_acc:.2f}%

  Each additional ring ELIMINATES some false positives.
  The false positives that survive are numbers that look like
  primes in ALL rings simultaneously.

  The question: can we add ENOUGH rings to drive the false
  positive rate to zero? If yes: the "extra dimension" gnome
  gives a perfect prime detector.

  If no: there exist composites that look like primes in
  EVERY quadratic ring (universal false positives).
""")

    # Check: do universal false positives exist?
    if len(tfp_indices) > 0:
        print(f"  Universal false positives EXIST: {len(tfp_indices)} found")
        print(f"  These are composites that split like primes in all 3 rings.")
        print(f"  Adding more rings may or may not eliminate them.")
    else:
        print(f"  No false positives with 3 rings!")
        print(f"  The extra-dimension approach might work!")

    # Plot
    fig, ax = plt.subplots(figsize=(8, 5))
    rings = [1, 2, 3]
    accs = [100*r1_acc, 100*joint_acc, 100*triple_acc]
    ax.bar(rings, accs, color=["steelblue", "green", "orange"], alpha=0.7)
    ax.set_xticks(rings)
    ax.set_xticklabels(["1 ring", "2 rings", "3 rings"])
    ax.set_ylabel("Prime detection accuracy (%)")
    ax.set_title("Extra dimensions improve prime detection")
    ax.set_ylim(80, 101)
    ax.axhline(100, color="red", ls="--", lw=1, label="Perfect (100%)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT / "joint_representation.png", dpi=150)
    print(f"\nsaved output/joint_representation.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
