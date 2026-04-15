"""
Task 4+5: Dual-ring torus visualization.

For twin primes where one member p = 1 (mod 8), p splits in BOTH
  Z[i]:        p = a^2 + b^2       -> theta_1 = arctan(b/a)
  Z[sqrt(-2)]: p = c^2 + 2*d^2     -> theta_2 = arctan(d*sqrt(2)/c)

Plot (theta_1, theta_2) on a flat torus.  Uniform coverage means the
two decompositions are independent for twin primes.  Clustering or
curves mean exploitable higher-dimensional structure.

Output:
  output/dual_ring_torus.png     -- scatter + 2D histogram
  output/dual_ring_marginals.png -- marginal distributions
  output/dual_ring_data.npz      -- raw (a,b,c,d) quadruples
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


# -- sieve + twins -----------------------------------------------------------

def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if ip[i]:
            ip[i * i :: 2 * i] = False
    return ip


# -- modular square root (Tonelli-Shanks via gmpy2) -------------------------

def mod_sqrt(n, p):
    """Return r with r^2 = n (mod p), or None."""
    n = n % p
    if n == 0:
        return 0
    pm = gmpy2.mpz(p)

    # quick check: is n a QR?
    if int(gmpy2.powmod(gmpy2.mpz(n), gmpy2.mpz((p - 1) // 2), pm)) != 1:
        return None

    # p = 3 mod 4: direct formula
    if p % 4 == 3:
        return int(gmpy2.powmod(gmpy2.mpz(n), gmpy2.mpz((p + 1) // 4), pm))

    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1

    # find QNR
    z = 2
    while int(gmpy2.powmod(gmpy2.mpz(z), gmpy2.mpz((p - 1) // 2), pm)) != p - 1:
        z += 1

    M = s
    c = int(gmpy2.powmod(gmpy2.mpz(z), gmpy2.mpz(q), pm))
    t = int(gmpy2.powmod(gmpy2.mpz(n), gmpy2.mpz(q), pm))
    R = int(gmpy2.powmod(gmpy2.mpz(n), gmpy2.mpz((q + 1) // 2), pm))

    while True:
        if t == 1:
            return R
        # least i with t^(2^i) = 1
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = int(gmpy2.powmod(gmpy2.mpz(c), gmpy2.mpz(1 << (M - i - 1)), pm))
        M = i
        c = (b * b) % p
        t = (t * c) % p
        R = (R * b) % p


# -- Cornacchia for a^2 + b^2 -----------------------------------------------

def cornacchia_sum2sq(p):
    """p = 1 mod 4 -> (a, b) with a >= b > 0, a^2+b^2=p."""
    pm = gmpy2.mpz(p)
    exp = gmpy2.mpz((p - 1) // 4)
    r = None
    for base in (2, 3, 5, 6, 7, 8, 10, 11, 13, 14, 15, 17, 19, 23):
        x = int(gmpy2.powmod(gmpy2.mpz(base), exp, pm))
        if (x * x) % p == p - 1:
            r = x if x <= p // 2 else p - x
            break
    if r is None:
        for base in range(24, 10000):
            x = int(gmpy2.powmod(gmpy2.mpz(base), exp, pm))
            if (x * x) % p == p - 1:
                r = x if x <= p // 2 else p - x
                break
    if r is None:
        raise RuntimeError(f"sqrt(-1) mod {p} failed")

    a0, a1 = p, r
    bound = int(gmpy2.isqrt(p))
    while a1 > bound:
        a0, a1 = a1, a0 % a1
    s = a1
    t = int(gmpy2.isqrt(p - s * s))
    if s * s + t * t != p:
        for d in (-1, 1, -2, 2):
            tc = t + d
            if tc > 0 and s * s + tc * tc == p:
                t = tc
                break
    return (s, t) if s >= t else (t, s)


# -- Cornacchia for c^2 + 2*d^2 ---------------------------------------------

def cornacchia_sum2d2(p):
    """p = 1 or 3 mod 8 -> (c, d) with c, d > 0, c^2+2*d^2=p."""
    r = mod_sqrt(p - 2, p)       # sqrt(-2) mod p
    if r is None:
        raise RuntimeError(f"sqrt(-2) mod {p} failed")
    if r > p // 2:
        r = p - r

    a0, a1 = p, r
    bound = int(gmpy2.isqrt(p))
    while a1 > bound:
        a0, a1 = a1, a0 % a1

    c = a1
    rem = p - c * c
    if rem <= 0 or rem % 2 != 0:
        raise RuntimeError(f"c^2+2d^2 descent failed for p={p}, c={c}")
    d2 = rem // 2
    d = int(gmpy2.isqrt(d2))
    if d * d != d2:
        for delta in (-1, 1, -2, 2):
            dc = d + delta
            if dc > 0 and dc * dc == d2:
                d = dc
                break
        else:
            raise RuntimeError(f"c^2+2d^2 failed: p={p}, c={c}, d2={d2}")
    return c, d


# -- main --------------------------------------------------------------------

def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    print(f"Sieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 3)
    twin_mask = is_prime[:-2] & is_prime[2:]
    twins_p = np.nonzero(twin_mask)[0]
    twins_p = twins_p[twins_p >= 3]
    print(f"  {len(twins_p):,} twin pairs  ({perf_counter()-t0:.1f}s)")

    # Filter: one member must be 1 mod 8
    print("Filtering to p = 1 (mod 8) members ...")
    targets = []
    for p in twins_p:
        p = int(p)
        if p % 8 == 1:
            targets.append(p)
        elif (p + 2) % 8 == 1:
            targets.append(p + 2)
        # pairs where p%8 in {3,5} have no member = 1 mod 8 -> skip

    print(f"  {len(targets):,} primes with dual decomposition")

    # Compute both decompositions
    print("Computing dual decompositions ...")
    aa, bb, cc, dd = [], [], [], []
    primes_ok = []
    failures = 0

    for i, p in enumerate(targets):
        try:
            a, b = cornacchia_sum2sq(p)
            c, d = cornacchia_sum2d2(p)
            aa.append(a)
            bb.append(b)
            cc.append(c)
            dd.append(d)
            primes_ok.append(p)
        except RuntimeError:
            failures += 1

        if (i + 1) % 50000 == 0:
            print(f"  {i+1:,}/{len(targets):,}  ({perf_counter()-t0:.1f}s)")

    n = len(primes_ok)
    print(f"  {n:,} decompositions ({failures} failures)  "
          f"({perf_counter()-t0:.1f}s)")

    aa = np.array(aa, dtype=np.int64)
    bb = np.array(bb, dtype=np.int64)
    cc = np.array(cc, dtype=np.int64)
    dd = np.array(dd, dtype=np.int64)
    pp = np.array(primes_ok, dtype=np.int64)

    # Angles
    theta1 = np.arctan2(bb.astype(float), aa.astype(float))    # (0, pi/4)
    theta2 = np.arctan2(dd.astype(float) * np.sqrt(2),
                        cc.astype(float))                       # (0, pi/2)

    # Normalise to [0, 1]
    u = theta1 / (np.pi / 4)
    v = theta2 / (np.pi / 2)

    # -- statistics -----------------------------------------------------------
    print("\n" + "=" * 60)
    print("RESULTS")
    print("=" * 60)
    print(f"Dual-ring primes: {n:,}")
    print(f"theta1 range: [{theta1.min():.4f}, {theta1.max():.4f}]  "
          f"(expected 0..{np.pi/4:.4f})")
    print(f"theta2 range: [{theta2.min():.4f}, {theta2.max():.4f}]  "
          f"(expected 0..{np.pi/2:.4f})")
    print(f"Pearson corr(theta1, theta2): {np.corrcoef(theta1, theta2)[0,1]:+.4f}")
    print(f"Pearson corr(u, v):           {np.corrcoef(u, v)[0,1]:+.4f}")

    # 2D chi-squared
    nbins = 20
    H, _, _ = np.histogram2d(u, v, bins=nbins, range=[[0, 1], [0, 1]])
    expected = n / (nbins * nbins)
    chi2_2d = float(np.sum((H - expected) ** 2 / expected))
    df_2d = nbins * nbins - 1
    chi2_sigma = (chi2_2d - df_2d) / np.sqrt(2 * df_2d)
    print(f"2D chi-squared ({nbins}x{nbins}): {chi2_2d:.1f}  "
          f"(df={df_2d}, {chi2_sigma:+.1f} sigma)")

    # Check for diagonal structure: correlation of u+v and u-v
    print(f"Corr(u+v, u-v): {np.corrcoef(u+v, u-v)[0,1]:+.6f}")

    # Quadrant counts
    print("\nQuadrant counts (u<0.5 vs u>0.5) x (v<0.5 vs v>0.5):")
    for iu, lu in enumerate(("u<.5", "u>.5")):
        for iv, lv in enumerate(("v<.5", "v>.5")):
            mask = ((u < 0.5) == (iu == 0)) & ((v < 0.5) == (iv == 0))
            cnt = int(mask.sum())
            print(f"  {lu}, {lv}: {cnt:>7,}  ({100*cnt/n:.1f}%)")
    print("=" * 60)

    # -- plots ----------------------------------------------------------------
    print("\nPlotting ...")

    fig, axes = plt.subplots(2, 2, figsize=(14, 12))

    # (a) Scatter plot on flat torus
    ax = axes[0, 0]
    step = max(1, n // 30000)
    ax.scatter(u[::step], v[::step], s=0.3, alpha=0.2, c="steelblue")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel("u = theta1 / (pi/4)   [Z[i] angle]")
    ax.set_ylabel("v = theta2 / (pi/2)   [Z[sqrt(-2)] angle]")
    ax.set_title(f"Flat torus (n={n:,}, sampled 1/{step})")
    ax.set_aspect("equal")

    # (b) 2D histogram (density on torus)
    ax = axes[0, 1]
    H_fine, xe, ye = np.histogram2d(u, v, bins=50,
                                    range=[[0, 1], [0, 1]])
    im = ax.imshow(H_fine.T, origin="lower", extent=[0, 1, 0, 1],
                   cmap="hot", aspect="equal", interpolation="nearest")
    ax.set_xlabel("u  [Z[i] angle]")
    ax.set_ylabel("v  [Z[sqrt(-2)] angle]")
    ax.set_title(f"2D density (50x50 bins, chi2 {chi2_sigma:+.1f} sigma)")
    plt.colorbar(im, ax=ax, label="Count")

    # (c) Marginal of theta1
    ax = axes[1, 0]
    ax.hist(theta1, bins=100, density=True, alpha=0.7, color="steelblue",
            edgecolor="none")
    ax.axhline(1.0 / (np.pi / 4), color="red", ls="--", lw=1.5,
               label="Uniform on (0, pi/4)")
    ax.set_xlabel("theta1 = arctan(b/a)")
    ax.set_ylabel("Density")
    ax.set_title("Marginal: Z[i] angle")
    ax.legend(fontsize=8)

    # (d) Marginal of theta2
    ax = axes[1, 1]
    ax.hist(theta2, bins=100, density=True, alpha=0.7, color="steelblue",
            edgecolor="none")
    ax.axhline(1.0 / (np.pi / 2), color="red", ls="--", lw=1.5,
               label="Uniform on (0, pi/2)")
    ax.set_xlabel("theta2 = arctan(d*sqrt(2)/c)")
    ax.set_ylabel("Density")
    ax.set_title("Marginal: Z[sqrt(-2)] angle")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "dual_ring_torus.png", dpi=150)
    print(f"  saved output/dual_ring_torus.png")

    # --- second figure: deviation heatmap ---
    fig2, ax2 = plt.subplots(figsize=(8, 7))
    dev = (H_fine.T - expected) / np.sqrt(expected)
    im2 = ax2.imshow(dev, origin="lower", extent=[0, 1, 0, 1],
                     cmap="RdBu_r", aspect="equal", interpolation="nearest",
                     vmin=-4, vmax=4)
    ax2.set_xlabel("u  [Z[i] angle]")
    ax2.set_ylabel("v  [Z[sqrt(-2)] angle]")
    ax2.set_title("Torus deviation from uniform (z-scores, 50x50)")
    plt.colorbar(im2, ax=ax2, label="z-score")
    fig2.tight_layout()
    fig2.savefig(OUTPUT / "dual_ring_deviation.png", dpi=150)
    print(f"  saved output/dual_ring_deviation.png")

    plt.close("all")

    np.savez(OUTPUT / "dual_ring_data.npz",
             primes=pp, a=aa, b=bb, c=cc, d=dd,
             theta1=theta1, theta2=theta2)
    print(f"  saved output/dual_ring_data.npz")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
