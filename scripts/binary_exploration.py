"""
Task 8: Binary (base-2) exploration of twin primes.

When you add 2 to a binary number, carries propagate through consecutive
trailing 1-bits.  p = ...0111  ->  p+2 = ...1001 (carry chain length 3).

This script explores:
  1. Carry chain length distribution for twin primes vs all primes
  2. Hamming weight (popcount) distribution
  3. XOR fingerprint analysis (p XOR (p+2))
  4. Bit-position bias: P(bit k = 1 | twin prime) vs P(bit k = 1 | prime)
  5. Bit-pair correlations unique to twins

Output:
  output/binary_analysis.png   -- 4-panel overview
  output/binary_carry.png      -- carry chain deep dive
  output/binary_data.npz       -- raw arrays
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

LIMIT = 10**8
OUTPUT = Path("output")


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if ip[i]:
            ip[i * i :: 2 * i] = False
    return ip


def carry_chain_length(p):
    """How many consecutive 1-bits above bit 1 in p?
    Equivalently, how many bits change when computing p+2.
    p is odd, so bit 0 = 1.  We add 2 (bit 1).
    If bit 1 = 0: no carry, chain = 0, only bit 1 flips.
    If bit 1 = 1: carry into bit 2.  If bit 2 = 1: carry into bit 3, etc.
    Chain length = number of consecutive 1-bits starting at bit 1."""
    # Shift right by 1 to look at bits 1, 2, 3, ...
    x = p >> 1
    # Count trailing 1-bits of x
    if x & 1 == 0:
        return 0
    count = 0
    while x & 1:
        count += 1
        x >>= 1
    return count


def popcount(n):
    """Number of 1-bits."""
    return bin(n).count("1")


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print(f"Sieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 3)

    # All odd primes
    all_primes = np.nonzero(is_prime[:LIMIT])[0]
    all_primes = all_primes[all_primes > 2]    # skip 2

    # Twin primes (lower member)
    twin_mask = is_prime[:-2] & is_prime[2:]
    twins = np.nonzero(twin_mask[:LIMIT])[0]
    twins = twins[twins >= 3]

    # Non-twin primes (for comparison)
    twin_set = set(twins.tolist()) | set((twins + 2).tolist())
    non_twins = np.array([p for p in all_primes if p not in twin_set],
                         dtype=np.int64)

    n_all = len(all_primes)
    n_twin = len(twins)
    n_nontwin = len(non_twins)
    t1 = perf_counter()
    print(f"  All primes > 2: {n_all:,}")
    print(f"  Twin pairs: {n_twin:,}")
    print(f"  Non-twin primes: {n_nontwin:,}")
    print(f"  ({t1-t0:.1f}s)")

    max_bits = int(np.log2(LIMIT)) + 1   # ~27 bits

    # ================================================================
    # 1. Carry chain length
    # ================================================================
    print("\nComputing carry chain lengths ...")

    ccl_twin = np.array([carry_chain_length(int(p)) for p in twins],
                        dtype=np.int32)
    # Sample non-twins for speed (same count as twins)
    rng = np.random.default_rng(42)
    sample_idx = rng.choice(n_nontwin, min(n_twin, n_nontwin), replace=False)
    nontwin_sample = non_twins[sample_idx]
    ccl_nontwin = np.array([carry_chain_length(int(p)) for p in nontwin_sample],
                           dtype=np.int32)
    # Also all primes (sample)
    all_sample = all_primes[rng.choice(n_all, n_twin, replace=False)]
    ccl_all = np.array([carry_chain_length(int(p)) for p in all_sample],
                       dtype=np.int32)

    max_ccl = max(ccl_twin.max(), ccl_nontwin.max(), ccl_all.max())

    print(f"  Twin mean CCL: {ccl_twin.mean():.4f}")
    print(f"  Non-twin mean CCL: {ccl_nontwin.mean():.4f}")
    print(f"  All primes mean CCL: {ccl_all.mean():.4f}")
    print(f"  Random expectation (geometric p=0.5): {1.0:.4f}")

    print("\n  Carry chain distribution:")
    print(f"  {'CCL':>4} {'twin%':>8} {'nontwin%':>10} {'all%':>8} {'ratio':>7}")
    for k in range(max_ccl + 1):
        t_frac = 100 * np.mean(ccl_twin == k)
        n_frac = 100 * np.mean(ccl_nontwin == k)
        a_frac = 100 * np.mean(ccl_all == k)
        ratio = t_frac / n_frac if n_frac > 0 else 0
        print(f"  {k:>4} {t_frac:>8.2f} {n_frac:>10.2f} {a_frac:>8.2f} {ratio:>7.3f}")

    # ================================================================
    # 2. Hamming weight (popcount)
    # ================================================================
    print("\nComputing Hamming weights ...")

    hw_twin = np.array([popcount(int(p)) for p in twins], dtype=np.int32)
    hw_nontwin = np.array([popcount(int(p)) for p in nontwin_sample],
                          dtype=np.int32)
    hw_all = np.array([popcount(int(p)) for p in all_sample], dtype=np.int32)

    print(f"  Twin mean HW: {hw_twin.mean():.4f}")
    print(f"  Non-twin mean HW: {hw_nontwin.mean():.4f}")
    print(f"  All primes mean HW: {hw_all.mean():.4f}")
    print(f"  Random odd number (~{max_bits} bits): ~{max_bits/2:.1f}")

    # ================================================================
    # 3. XOR fingerprint: p XOR (p+2)
    # ================================================================
    print("\nXOR fingerprint analysis ...")

    xor_twin = np.array([int(p) ^ int(p + 2) for p in twins], dtype=np.int64)
    # XOR for adding 2: the pattern is always (2^(k+1) - 2) for carry chain k
    # That is: ...0 followed by k+1 ones followed by 0
    # But XOR(p, p+2) = a mask of changed bits

    # popcount of XOR = number of bits that changed
    xor_popcount_twin = np.array([popcount(int(x)) for x in xor_twin],
                                 dtype=np.int32)

    print(f"  Mean bits changed (twin): {xor_popcount_twin.mean():.4f}")
    print(f"  Distribution of bits changed:")
    for k in range(1, min(xor_popcount_twin.max() + 1, 15)):
        frac = 100 * np.mean(xor_popcount_twin == k)
        if frac > 0.01:
            print(f"    {k} bits: {frac:.2f}%")

    # ================================================================
    # 4. Bit-position bias
    # ================================================================
    print("\nBit-position bias (twin vs all primes) ...")

    def bit_frequencies(primes, n_bits):
        """Fraction of primes with bit k = 1, for each k."""
        freq = np.zeros(n_bits)
        for p in primes:
            p = int(p)
            for k in range(n_bits):
                if p & (1 << k):
                    freq[k] += 1
        return freq / len(primes)

    # Use samples for speed
    bf_twin = bit_frequencies(twins[:50000], max_bits)
    bf_all = bit_frequencies(all_sample[:50000], max_bits)

    print(f"  {'bit':>4} {'twin%':>8} {'all%':>8} {'diff':>8}")
    for k in range(max_bits):
        diff = bf_twin[k] - bf_all[k]
        if abs(diff) > 0.001 or k < 5 or k > max_bits - 3:
            print(f"  {k:>4} {100*bf_twin[k]:>8.3f} {100*bf_all[k]:>8.3f} "
                  f"{100*diff:>+8.3f}")

    # ================================================================
    # 5. Bit-pair correlations (bit k AND bit k+1)
    # ================================================================
    print("\nConsecutive bit-pair correlations ...")

    def bit_pair_freq(primes, n_bits):
        """P(bit k = 1 AND bit k+1 = 1) for each k."""
        freq = np.zeros(n_bits - 1)
        for p in primes:
            p = int(p)
            for k in range(n_bits - 1):
                if (p & (1 << k)) and (p & (1 << (k + 1))):
                    freq[k] += 1
        return freq / len(primes)

    bp_twin = bit_pair_freq(twins[:50000], max_bits)
    bp_all = bit_pair_freq(all_sample[:50000], max_bits)

    print(f"  {'bits':>6} {'twin%':>8} {'all%':>8} {'diff':>8}")
    for k in range(min(max_bits - 1, 20)):
        diff = bp_twin[k] - bp_all[k]
        if abs(diff) > 0.001 or k < 4:
            print(f"  {k:>2},{k+1:<2} {100*bp_twin[k]:>8.3f} "
                  f"{100*bp_all[k]:>8.3f} {100*diff:>+8.3f}")

    t2 = perf_counter()
    print(f"\nAnalysis complete ({t2-t0:.1f}s)")

    # ================================================================
    # Plots
    # ================================================================
    print("\nPlotting ...")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) Carry chain distribution
    ax = axes[0, 0]
    bins = np.arange(max_ccl + 2) - 0.5
    ax.hist(ccl_twin, bins=bins, density=True, alpha=0.6, color="blue",
            label="Twin primes")
    ax.hist(ccl_nontwin, bins=bins, density=True, alpha=0.6, color="gray",
            label="Non-twin primes")
    # Geometric reference: P(CCL=k) = 0.5^(k+1) for random odd numbers
    k_ref = np.arange(max_ccl + 1)
    ax.plot(k_ref, 0.5 ** (k_ref + 1), "ro-", ms=4, lw=1,
            label="Random (geometric)")
    ax.set_xlabel("Carry chain length")
    ax.set_ylabel("Fraction")
    ax.set_title("Carry chain length when adding 2")
    ax.legend(fontsize=8)

    # (b) Hamming weight distribution
    ax = axes[0, 1]
    hw_range = (min(hw_twin.min(), hw_all.min()),
                max(hw_twin.max(), hw_all.max()))
    hw_bins = np.arange(hw_range[0] - 0.5, hw_range[1] + 1.5)
    ax.hist(hw_twin, bins=hw_bins, density=True, alpha=0.6, color="blue",
            label="Twin primes")
    ax.hist(hw_all, bins=hw_bins, density=True, alpha=0.6, color="gray",
            label="All primes")
    ax.set_xlabel("Hamming weight (number of 1-bits)")
    ax.set_ylabel("Density")
    ax.set_title("Hamming weight distribution")
    ax.legend(fontsize=8)

    # (c) Bit-position bias
    ax = axes[1, 0]
    bits_x = np.arange(max_bits)
    ax.bar(bits_x - 0.15, 100 * bf_twin, width=0.3, alpha=0.7,
           color="blue", label="Twin primes")
    ax.bar(bits_x + 0.15, 100 * bf_all, width=0.3, alpha=0.7,
           color="gray", label="All primes")
    ax.set_xlabel("Bit position")
    ax.set_ylabel("P(bit = 1) %")
    ax.set_title("Bit-position frequency")
    ax.legend(fontsize=8)
    ax.set_xlim(-0.5, max_bits - 0.5)

    # (d) Carry chain length vs prime size
    ax = axes[1, 1]
    # bin by bit-length and show mean CCL
    twin_bitlen = np.array([int(p).bit_length() for p in twins],
                           dtype=np.int32)
    bl_vals = sorted(set(twin_bitlen))
    mean_ccl_by_bl = [ccl_twin[twin_bitlen == bl].mean() for bl in bl_vals]
    count_by_bl = [int(np.sum(twin_bitlen == bl)) for bl in bl_vals]
    ax.bar(bl_vals, mean_ccl_by_bl, color="steelblue", alpha=0.7)
    ax.axhline(1.0, color="red", ls="--", lw=1, label="Random expected (1.0)")
    ax.set_xlabel("Bit length of prime")
    ax.set_ylabel("Mean carry chain length")
    ax.set_title("Mean CCL by prime size")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "binary_analysis.png", dpi=150)
    print(f"  saved output/binary_analysis.png")

    # --- carry chain deep dive ---
    fig2, axes2 = plt.subplots(1, 3, figsize=(16, 5))

    # XOR popcount distribution
    ax = axes2[0]
    xbins = np.arange(0.5, xor_popcount_twin.max() + 1.5)
    ax.hist(xor_popcount_twin, bins=xbins, density=True, color="steelblue",
            alpha=0.7)
    ax.set_xlabel("Bits changed (popcount of XOR)")
    ax.set_ylabel("Fraction")
    ax.set_title("How many bits change in p -> p+2")

    # CCL conditional on twin: P(twin | CCL=k) relative enrichment
    ax = axes2[1]
    # For each CCL, what fraction of primes with that CCL are twins?
    # Need all primes' CCL
    all_primes_small = all_primes[all_primes < 10**7]  # smaller set for speed
    is_twin_small = np.array([int(p) in twin_set for p in all_primes_small])
    ccl_small = np.array([carry_chain_length(int(p)) for p in all_primes_small],
                         dtype=np.int32)
    base_rate = is_twin_small.mean()
    enrichment = []
    ccl_range = range(min(ccl_small.max() + 1, 12))
    for k in ccl_range:
        mask = ccl_small == k
        if mask.sum() > 100:
            rate = is_twin_small[mask].mean()
            enrichment.append(rate / base_rate)
        else:
            enrichment.append(0)
    ax.bar(list(ccl_range), enrichment, color="steelblue", alpha=0.7)
    ax.axhline(1.0, color="red", ls="--", lw=1, label="Baseline")
    ax.set_xlabel("Carry chain length")
    ax.set_ylabel("Twin enrichment (rate / baseline)")
    ax.set_title("P(twin | CCL=k) relative to baseline")
    ax.legend(fontsize=8)

    # Consecutive bit-pair difference (twin vs all)
    ax = axes2[2]
    diff = 100 * (bp_twin - bp_all)
    ax.bar(range(len(diff)), diff, color="steelblue", alpha=0.7)
    ax.axhline(0, color="black", lw=0.5)
    ax.set_xlabel("Bit pair (k, k+1)")
    ax.set_ylabel("Twin - All (percentage points)")
    ax.set_title("Consecutive 1-1 pair excess in twins")

    fig2.tight_layout()
    fig2.savefig(OUTPUT / "binary_carry.png", dpi=150)
    print(f"  saved output/binary_carry.png")

    plt.close("all")

    np.savez(OUTPUT / "binary_data.npz",
             ccl_twin=ccl_twin, ccl_nontwin=ccl_nontwin,
             hw_twin=hw_twin, hw_all=hw_all,
             xor_popcount=xor_popcount_twin,
             bf_twin=bf_twin, bf_all=bf_all,
             bp_twin=bp_twin, bp_all=bp_all)
    print(f"  saved output/binary_data.npz")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
