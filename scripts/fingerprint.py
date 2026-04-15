"""
Task 3: Algebraic fingerprint difficulty vs gap size.

For each even gap n = 2, 4, ..., 246:
  - Count prime pairs (p, p+n) up to 10^8
  - Compute Hardy-Littlewood singular series S(n)
  - Compute Gaussian integer "algebraic complexity" of n
  - Plot normalised ratio (actual / predicted) vs complexity

Hypothesis: n=2 has the SIMPLEST Gaussian fingerprint
(pure ramification). If an algebraic approach's difficulty correlates
with fingerprint complexity, n=2 should be the most natural target --
the opposite of the current situation where n=246 was proved first.

Output:
  output/fingerprint.png       -- 4-panel analysis
  output/fingerprint_data.npz  -- all computed arrays
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sympy import factorint
from pathlib import Path
from time import perf_counter

LIMIT = 10**8
MAX_GAP = 246
OUTPUT = Path("output")


# -- helpers ------------------------------------------------------------------

def sieve_primes(limit):
    is_prime = np.ones(limit, dtype=np.bool_)
    is_prime[0] = is_prime[1] = False
    is_prime[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if is_prime[i]:
            is_prime[i * i :: 2 * i] = False
    return is_prime


def compute_C2(is_prime, cap=100000):
    """Twin prime constant C_2 = prod_{p>=3} (1 - 1/(p-1)^2)."""
    C2 = 1.0
    for p in range(3, cap):
        if is_prime[p]:
            C2 *= 1.0 - 1.0 / ((p - 1) ** 2)
    return C2


def compute_li2(N, pts=200000):
    """Integral from 2 to N of dt / (log t)^2."""
    t = np.linspace(2.0, float(N), pts)
    return float(np.trapezoid(1.0 / np.log(t) ** 2, t))


def singular_series(n, C2):
    """S(n) = 2 * C_2 * prod_{odd p | n} [(p-1)/(p-2)]."""
    S = 2.0 * C2
    for p in factorint(n):
        if p >= 3:
            S *= (p - 1) / (p - 2)
    return S


def gaussian_complexity(n):
    """Return dict of algebraic complexity metrics for n in Z[i]."""
    factors = factorint(n)
    n_split = n_inert = 0
    omega_Gi = 0          # distinct Gaussian prime factors

    for p in factors:
        if p == 2:
            omega_Gi += 1               # (1+i) only
        elif p % 4 == 1:
            n_split += 1
            omega_Gi += 2               # pi, conjugate(pi)
        else:
            n_inert += 1
            omega_Gi += 1               # p stays prime

    return dict(omega_Q=len(factors), omega_Gi=omega_Gi,
                n_split=n_split, n_inert=n_inert,
                v2=factors.get(2, 0))


def classify_gap(n):
    """Categorise n by its Gaussian factorisation type."""
    gc = gaussian_complexity(n)
    has_split = gc["n_split"] > 0
    has_inert = gc["n_inert"] > 0
    if not has_split and not has_inert:
        return "pure 2-power"
    if has_split and not has_inert:
        return "split only"
    if has_inert and not has_split:
        return "inert only"
    return "mixed"


# -- main --------------------------------------------------------------------

def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # sieve
    print(f"Sieving up to {LIMIT + MAX_GAP + 1:,} ...")
    is_prime = sieve_primes(LIMIT + MAX_GAP + 1)
    print(f"  {perf_counter() - t0:.1f}s")

    C2 = compute_C2(is_prime)
    L2 = compute_li2(LIMIT)
    print(f"C_2   = {C2:.8f}")
    print(f"li_2  = {L2:,.0f}")

    # gaps
    gaps = np.arange(2, MAX_GAP + 1, 2)
    ng = len(gaps)

    actual    = np.zeros(ng, dtype=np.int64)
    S_arr     = np.zeros(ng)
    predicted = np.zeros(ng)
    og        = np.zeros(ng, dtype=np.int32)     # omega_Gi
    oq        = np.zeros(ng, dtype=np.int32)     # omega_Q
    ns        = np.zeros(ng, dtype=np.int32)     # n_split
    ni        = np.zeros(ng, dtype=np.int32)     # n_inert
    v2_arr    = np.zeros(ng, dtype=np.int32)
    cat       = []                                # category strings

    print(f"\nCounting pairs for {ng} gaps ...")
    for i, n in enumerate(gaps):
        n = int(n)
        actual[i] = int(np.sum(is_prime[:LIMIT] & is_prime[n : LIMIT + n]))
        S_arr[i]  = singular_series(n, C2)
        predicted[i] = S_arr[i] * L2

        gc = gaussian_complexity(n)
        og[i] = gc["omega_Gi"]
        oq[i] = gc["omega_Q"]
        ns[i] = gc["n_split"]
        ni[i] = gc["n_inert"]
        v2_arr[i] = gc["v2"]
        cat.append(classify_gap(n))

    ratio = actual / predicted
    t1 = perf_counter()
    print(f"  {t1 - t0:.1f}s total")

    # -- results table --------------------------------------------------------
    print("\n" + "=" * 75)
    print(f"{'n':>4} {'actual':>10} {'predicted':>10} {'ratio':>7} {'S(n)':>8}"
          f" {'g_omeg':>6} {'split':>5} {'inert':>5} {'type'}")
    print("-" * 75)
    for i, n in enumerate(gaps):
        if n <= 30 or n % 30 == 0 or n == MAX_GAP:
            print(f"{n:>4} {actual[i]:>10,} {predicted[i]:>10,.0f} "
                  f"{ratio[i]:>7.4f} {S_arr[i]:>8.4f} {og[i]:>6} "
                  f"{ns[i]:>5} {ni[i]:>5} {cat[i]}")

    print("=" * 75)
    print(f"Mean ratio : {ratio.mean():.4f}")
    print(f"Std  ratio : {ratio.std():.4f}")
    print(f"n=2  ratio : {ratio[0]:.4f}  (rank {1 + int(np.sum(ratio > ratio[0]))} "
          f"of {ng})")

    # -- correlations ---------------------------------------------------------
    print("\nCorrelation of ratio with complexity metrics:")
    for name, arr in [("omega_Gi", og), ("omega_Q", oq),
                      ("n_split", ns), ("n_inert", ni), ("v2", v2_arr),
                      ("gap n", gaps)]:
        r = np.corrcoef(ratio, arr.astype(float))[0, 1]
        print(f"  {name:>10}: r = {r:+.4f}")

    # mean ratio by category
    print("\nMean ratio by Gaussian factorisation type:")
    for label in ("pure 2-power", "split only", "inert only", "mixed"):
        mask = np.array([c == label for c in cat])
        if mask.any():
            print(f"  {label:>14}: {ratio[mask].mean():.4f}  "
                  f"(n={int(mask.sum())}, std={ratio[mask].std():.4f})")

    # mean ratio by omega_Gi
    print("\nMean ratio by omega_Gi:")
    for g in sorted(set(og)):
        mask = og == g
        print(f"  omega_Gi={g}: {ratio[mask].mean():.4f}  "
              f"(n={int(mask.sum())}, std={ratio[mask].std():.4f})")

    # -- plots ----------------------------------------------------------------
    print("\nPlotting ...")

    cat_colors = {"pure 2-power": "red", "split only": "blue",
                  "inert only": "green", "mixed": "gray"}
    colors = [cat_colors[c] for c in cat]

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) S(n) vs gap
    ax = axes[0, 0]
    ax.scatter(gaps, S_arr, c=colors, s=15, alpha=0.7)
    ax.set_xlabel("Gap n")
    ax.set_ylabel("S(n)")
    ax.set_title("Hardy-Littlewood singular series by gap")
    # legend
    for label, clr in cat_colors.items():
        ax.scatter([], [], c=clr, s=30, label=label)
    ax.legend(fontsize=7, loc="upper left")

    # (b) ratio vs gap
    ax = axes[0, 1]
    ax.scatter(gaps, ratio, c=colors, s=15, alpha=0.7)
    ax.axhline(1.0, color="black", ls="--", lw=0.5)
    ax.axhline(ratio.mean(), color="gray", ls=":", lw=0.5)
    # highlight n=2
    ax.scatter([2], [ratio[0]], c="red", s=80, edgecolors="black",
               zorder=5, label=f"n=2 ({ratio[0]:.4f})")
    ax.set_xlabel("Gap n")
    ax.set_ylabel("Actual / Predicted")
    ax.set_title("H-L accuracy by gap")
    ax.legend(fontsize=8)

    # (c) ratio vs omega_Gi  -- THE key plot
    ax = axes[1, 0]
    # jitter x for visibility
    jitter = np.random.default_rng(42).uniform(-0.15, 0.15, ng)
    ax.scatter(og + jitter, ratio, c=colors, s=15, alpha=0.7)
    ax.axhline(1.0, color="black", ls="--", lw=0.5)
    # per-group means
    for g in sorted(set(og)):
        m = og == g
        ax.plot(g, ratio[m].mean(), "kD", ms=8, zorder=5)
    ax.scatter([og[0] + jitter[0]], [ratio[0]], c="red", s=80,
               edgecolors="black", zorder=6, label="n=2")
    ax.set_xlabel("omega_Gi  (# distinct Gaussian prime factors)")
    ax.set_ylabel("Actual / Predicted")
    ax.set_title("H-L accuracy vs Gaussian complexity")
    ax.legend(fontsize=8)

    # (d) ratio vs n_split
    ax = axes[1, 1]
    jitter2 = np.random.default_rng(99).uniform(-0.15, 0.15, ng)
    ax.scatter(ns + jitter2, ratio, c=colors, s=15, alpha=0.7)
    ax.axhline(1.0, color="black", ls="--", lw=0.5)
    for s_val in sorted(set(ns)):
        m = ns == s_val
        ax.plot(s_val, ratio[m].mean(), "kD", ms=8, zorder=5)
    ax.set_xlabel("n_split  (# split prime factors in gap)")
    ax.set_ylabel("Actual / Predicted")
    ax.set_title("H-L accuracy vs split-prime count")

    fig.tight_layout()
    fig.savefig(OUTPUT / "fingerprint.png", dpi=150)
    print(f"  saved output/fingerprint.png")

    plt.close("all")

    np.savez(OUTPUT / "fingerprint_data.npz",
             gaps=gaps, actual=actual, predicted=predicted,
             ratio=ratio, S_values=S_arr, omega_Gi=og, omega_Q=oq,
             n_split=ns, n_inert=ni, v2=v2_arr)
    print(f"  saved output/fingerprint_data.npz")

    print(f"\nTotal: {perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
