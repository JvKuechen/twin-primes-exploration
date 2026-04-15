"""
Task 2b: Deep dive on Friedlander-Iwaniec growth rate.

Regenerates F-I data with (a, b) pairs stored, then runs:
  1. Exponent stability -- how alpha/beta change with fitting cutoff
  2. Congruence sweet spot search -- which (a mod m, b mod m) maximize twin rate
  3. v-2 vs v+2 asymmetry -- and how it varies with prime size

Output:
  output/fi_deep_dive.png     -- 4-panel analysis plot
  output/fi_sweet_spots.png   -- congruence heatmaps at multiple moduli
  output/fi_deep_data.npz     -- enriched data with (a, b) pairs
"""

import numpy as np
import gmpy2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

LIMIT = 10**10
OUTPUT = Path("output")


# ---------------------------------------------------------------------------
# Part 1: regenerate with (a, b) pairs
# ---------------------------------------------------------------------------

def generate_fi_data():
    """Return (primes_sorted, a_arr, b_arr, is_twin, twin_types)."""
    b_max = int(LIMIT ** 0.25)
    while b_max ** 4 >= LIMIT:
        b_max -= 1

    print(f"Regenerating F-I data up to {LIMIT:.0e} with (a,b) pairs ...")

    fi_primes = {}       # v -> (a, b)
    fi_twin_type = {}    # v -> bitmask: 1=v-2 prime, 2=v+2 prime

    for b in range(1, b_max + 1):
        b4 = b ** 4
        rem = LIMIT - b4
        if rem < 1:
            break
        a_max = int(gmpy2.isqrt(rem))
        if a_max < 1:
            break
        a_start = 1 if b % 2 == 0 else 2
        a_arr = np.arange(a_start, a_max + 1, 2, dtype=np.int64)
        if len(a_arr) == 0:
            continue

        v_arr = a_arr ** 2 + np.int64(b4)
        for a_val, v in zip(a_arr.tolist(), v_arr.tolist()):
            if v not in fi_primes and gmpy2.is_prime(v):
                fi_primes[v] = (a_val, b)
                lo = bool(gmpy2.is_prime(v - 2))
                hi = bool(gmpy2.is_prime(v + 2))
                if lo or hi:
                    fi_twin_type[v] = (1 if lo else 0) | (2 if hi else 0)

    # sort and build arrays
    vs = np.array(sorted(fi_primes), dtype=np.int64)
    aa = np.array([fi_primes[int(v)][0] for v in vs], dtype=np.int64)
    bb = np.array([fi_primes[int(v)][1] for v in vs], dtype=np.int64)
    tw = np.array([int(v) in fi_twin_type for v in vs], dtype=np.bool_)
    tt = np.array([fi_twin_type.get(int(v), 0) for v in vs], dtype=np.int8)
    return vs, aa, bb, tw, tt


# ---------------------------------------------------------------------------
# Part 2: exponent stability
# ---------------------------------------------------------------------------

def exponent_stability(primes, twins):
    """Fit alpha, beta at varying lower cutoffs."""
    cutoffs = [1e4, 3e4, 1e5, 3e5, 1e6, 3e6, 1e7, 3e7, 1e8, 3e8, 1e9, 3e9]
    results = {"cutoff": [], "alpha_p": [], "beta_p": [],
               "alpha_t": [], "beta_t": []}

    def _fit(vals, cutoff):
        x = vals.astype(np.float64)
        c = np.arange(1, len(x) + 1, dtype=np.float64)
        m = x > cutoff
        if m.sum() < 100:
            return None, None
        lx = np.log(x[m])
        A = np.column_stack([np.ones_like(lx), lx, np.log(lx)])
        co, _, _, _ = np.linalg.lstsq(A, np.log(c[m]), rcond=None)
        return co[1], co[2]

    print("\n--- Exponent stability ---")
    print(f"{'cutoff':>12}  {'a_primes':>9} {'b_primes':>9}  "
          f"{'a_twins':>9} {'b_twins':>9}")
    for co in cutoffs:
        ap, bp = _fit(primes, co)
        at, bt = _fit(twins, co)
        if ap is None or at is None:
            continue
        results["cutoff"].append(co)
        results["alpha_p"].append(ap)
        results["beta_p"].append(bp)
        results["alpha_t"].append(at)
        results["beta_t"].append(bt)
        print(f"  {co:>10.0e}  {ap:>9.4f} {bp:>9.3f}  {at:>9.4f} {bt:>9.3f}")

    print(f"  {'predicted':>10}  {'0.7500':>9} {'-1.000':>9}  "
          f"{'0.7500':>9} {'-2.000':>9}")
    return results


# ---------------------------------------------------------------------------
# Part 3: congruence sweet spot search
# ---------------------------------------------------------------------------

def sweet_spot_search(a_arr, b_arr, is_twin, n_primes, n_twins):
    """Find (a mod m, b mod m) classes with highest twin rates."""
    base_rate = n_twins / n_primes

    print("\n--- Congruence sweet spot search ---")
    print(f"Baseline twin rate: {100 * base_rate:.2f}%\n")

    all_hits = []

    for m in (6, 10, 12, 30):
        am = a_arr % m
        bm = b_arr % m
        for ra in range(m):
            for rb in range(m):
                mask = (am == ra) & (bm == rb)
                np_ = int(mask.sum())
                if np_ < 100:
                    continue
                nt_ = int((mask & is_twin).sum())
                rate = nt_ / np_
                all_hits.append((m, ra, rb, np_, nt_, rate, rate / base_rate))

    # sort by ratio descending
    all_hits.sort(key=lambda x: -x[6])

    print("Top 15 sweet spots (highest twin-rate amplification):")
    print(f"  {'mod':>4} {'a%m':>4} {'b%m':>4}  {'primes':>8} {'twins':>7} "
          f"{'rate%':>7}  {'vs base':>8}")
    for m, ra, rb, np_, nt_, rate, ratio in all_hits[:15]:
        print(f"  {m:>4} {ra:>4} {rb:>4}  {np_:>8,} {nt_:>7,} "
              f"{100*rate:>7.2f}  {ratio:>7.2f}x")

    print("\nBottom 5 cold spots:")
    for m, ra, rb, np_, nt_, rate, ratio in all_hits[-5:]:
        print(f"  {m:>4} {ra:>4} {rb:>4}  {np_:>8,} {nt_:>7,} "
              f"{100*rate:>7.2f}  {ratio:>7.2f}x")

    return all_hits


# ---------------------------------------------------------------------------
# Part 4: v-2 vs v+2 asymmetry
# ---------------------------------------------------------------------------

def twin_asymmetry(twins_sorted, twin_types_twin):
    """Analyse v-2 vs v+2 bias and how it changes with prime size."""
    n = len(twins_sorted)
    n_lo   = int(np.sum(twin_types_twin == 1))
    n_hi   = int(np.sum(twin_types_twin == 2))
    n_both = int(np.sum(twin_types_twin == 3))

    print("\n--- v-2 vs v+2 asymmetry ---")
    print(f"  v-2 prime only  : {n_lo:>8,}  ({100*n_lo/n:.1f}%)")
    print(f"  v+2 prime only  : {n_hi:>8,}  ({100*n_hi/n:.1f}%)")
    print(f"  Both            : {n_both:>8,}  ({100*n_both/n:.1f}%)")
    print(f"  Ratio lo/hi     : {n_lo / max(n_hi, 1):.4f}")

    # by quartile
    q = [0] + [int(twins_sorted[n * i // 4]) for i in range(1, 4)] + [int(LIMIT + 1)]
    print("\n  By quartile:")
    for i in range(4):
        m = (twins_sorted >= q[i]) & (twins_sorted < q[i + 1])
        tt = twin_types_twin[m]
        tq = len(tt)
        if tq == 0:
            continue
        lo = int(np.sum(tt == 1))
        hi = int(np.sum(tt == 2))
        bo = int(np.sum(tt == 3))
        print(f"    Q{i+1} [{q[i]:.1e},{q[i+1]:.1e}): "
              f"lo={100*lo/tq:.1f}% hi={100*hi/tq:.1f}% "
              f"both={100*bo/tq:.1f}%  (n={tq:,})")


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def make_plots(stab, primes, a_arr, b_arr, is_twin,
               twins_sorted, twin_types_twin, n_primes, n_twins):

    base_rate = 100 * n_twins / n_primes

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) alpha stability
    ax = axes[0, 0]
    ax.plot(stab["cutoff"], stab["alpha_t"], "bo-", ms=5, label="Twins")
    ax.plot(stab["cutoff"], stab["alpha_p"], "rs-", ms=5, label="Primes")
    ax.axhline(0.75, color="green", ls="--", lw=1.5, label="Predicted 0.75")
    ax.set_xscale("log")
    ax.set_xlabel("Lower cutoff for fit")
    ax.set_ylabel("Fitted alpha (x exponent)")
    ax.set_title("Exponent stability")
    ax.legend(fontsize=8)
    ax.set_ylim(0.55, 0.90)

    # (b) beta stability
    ax = axes[0, 1]
    ax.plot(stab["cutoff"], stab["beta_t"], "bo-", ms=5, label="Twins")
    ax.plot(stab["cutoff"], stab["beta_p"], "rs-", ms=5, label="Primes")
    ax.axhline(-2, color="blue", ls=":", lw=1, alpha=0.5, label="Predicted twins (-2)")
    ax.axhline(-1, color="red", ls=":", lw=1, alpha=0.5, label="Predicted primes (-1)")
    ax.set_xscale("log")
    ax.set_xlabel("Lower cutoff for fit")
    ax.set_ylabel("Fitted beta (log correction)")
    ax.set_title("Log-correction exponent stability")
    ax.legend(fontsize=8)

    # (c) congruence heatmap mod 6
    ax = axes[1, 0]
    m = 6
    am = a_arr % m
    bm = b_arr % m
    grid = np.full((m, m), np.nan)
    for ra in range(m):
        for rb in range(m):
            mask = (am == ra) & (bm == rb)
            np_ = int(mask.sum())
            if np_ >= 50:
                grid[ra, rb] = 100 * int((mask & is_twin).sum()) / np_
    im = ax.imshow(grid, cmap="RdYlGn", aspect="auto",
                   origin="lower", interpolation="nearest")
    ax.set_xlabel("b mod 6")
    ax.set_ylabel("a mod 6")
    ax.set_title(f"Twin rate % by (a, b) mod 6  [base {base_rate:.1f}%]")
    ax.set_xticks(range(m))
    ax.set_yticks(range(m))
    plt.colorbar(im, ax=ax, label="Twin rate %")
    for ra in range(m):
        for rb in range(m):
            v = grid[ra, rb]
            if not np.isnan(v):
                ax.text(rb, ra, f"{v:.1f}", ha="center", va="center",
                        fontsize=7, color="black")

    # (d) running v-2 / v+2 fraction
    ax = axes[1, 1]
    n_t = len(twins_sorted)
    win = max(10, n_t // 50)
    lo_frac = np.convolve((twin_types_twin & 1).astype(np.float64),
                          np.ones(win) / win, mode="valid")
    hi_frac = np.convolve(((twin_types_twin >> 1) & 1).astype(np.float64),
                          np.ones(win) / win, mode="valid")
    sx = twins_sorted[win // 2 : win // 2 + len(lo_frac)].astype(np.float64)
    step = max(1, len(sx) // 2000)
    ax.plot(sx[::step], lo_frac[::step], "b-", lw=1, label="P(v-2 prime)")
    ax.plot(sx[::step], hi_frac[::step], "r-", lw=1, label="P(v+2 prime)")
    ax.axhline(0.5, color="gray", ls="--", lw=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("Prime v")
    ax.set_ylabel("Fraction (smoothed)")
    ax.set_title("Twin-type fraction vs prime size")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "fi_deep_dive.png", dpi=150)
    print(f"  saved  output/fi_deep_dive.png")

    # --- second figure: heatmaps at mod 6, 10, 30 ---
    fig2, axes2 = plt.subplots(1, 3, figsize=(18, 5))
    for idx, m in enumerate((6, 10, 30)):
        ax = axes2[idx]
        am = a_arr % m
        bm = b_arr % m
        grid = np.full((m, m), np.nan)
        for ra in range(m):
            for rb in range(m):
                mask = (am == ra) & (bm == rb)
                np_ = int(mask.sum())
                if np_ >= 30:
                    grid[ra, rb] = 100 * int((mask & is_twin).sum()) / np_
        im = ax.imshow(grid, cmap="RdYlGn", aspect="auto",
                       origin="lower", interpolation="nearest")
        ax.set_xlabel(f"b mod {m}")
        ax.set_ylabel(f"a mod {m}")
        ax.set_title(f"Twin rate % mod {m}")
        plt.colorbar(im, ax=ax, label="%")
        if m <= 10:
            ax.set_xticks(range(m))
            ax.set_yticks(range(m))
            for ra in range(m):
                for rb in range(m):
                    v = grid[ra, rb]
                    if not np.isnan(v):
                        ax.text(rb, ra, f"{v:.0f}", ha="center",
                                va="center", fontsize=6, color="black")
    fig2.tight_layout()
    fig2.savefig(OUTPUT / "fi_sweet_spots.png", dpi=150)
    print(f"  saved  output/fi_sweet_spots.png")

    plt.close("all")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    primes, aa, bb, tw, tt = generate_fi_data()
    n_primes = len(primes)
    n_twins = int(tw.sum())
    t1 = perf_counter()
    print(f"  {n_primes:,} primes, {n_twins:,} twins ({t1 - t0:.1f}s)\n")

    twins_sorted = primes[tw]
    tt_twin = tt[tw]

    stab = exponent_stability(primes, twins_sorted)
    sweet_spot_search(aa, bb, tw, n_primes, n_twins)
    twin_asymmetry(twins_sorted, tt_twin)

    print("\nGenerating plots ...")
    make_plots(stab, primes, aa, bb, tw, twins_sorted, tt_twin,
               n_primes, n_twins)

    np.savez(OUTPUT / "fi_deep_data.npz",
             primes=primes, a_vals=aa, b_vals=bb,
             is_twin=tw, twin_types=tt)
    print(f"  saved  output/fi_deep_data.npz")

    print(f"\nTotal elapsed: {perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
