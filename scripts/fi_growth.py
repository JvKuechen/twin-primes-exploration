"""
Task 2: Growth rate on the Friedlander-Iwaniec curve.

Generate all values a^2 + b^4 up to LIMIT, find which are prime,
and which form twin pairs (p, p+-2 both prime).  Fit the twin count
growth rate against the predicted N^{3/4} / (log N)^2.

If the data matches the prediction, the F-I subfamily approach to
twin primes is viable.  If the count flatlines, the approach is dead.

Output:
  output/fi_growth.png        -- log-log cumulative counts + fits
  output/fi_convergence.png   -- normalized count convergence check
  output/fi_data.npz          -- raw data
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


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    b_max = int(LIMIT ** 0.25)
    while b_max ** 4 >= LIMIT:
        b_max -= 1

    print(f"Limit : {LIMIT:.0e}")
    print(f"b range : 1 .. {b_max}")
    print()

    fi_primes_set = set()
    fi_twins_set = set()
    total_tested = 0

    for b in range(1, b_max + 1):
        b4 = b ** 4
        remainder = LIMIT - b4
        if remainder < 1:
            break
        a_max = int(gmpy2.isqrt(remainder))
        if a_max < 1:
            break

        # v = a^2 + b^4 must be odd to have any chance of being prime (>2)
        # b even => b^4 even => need a odd;  b odd => b^4 odd => need a even
        a_start = 1 if b % 2 == 0 else 2
        a_arr = np.arange(a_start, a_max + 1, 2, dtype=np.int64)
        if len(a_arr) == 0:
            continue

        v_arr = a_arr ** 2 + np.int64(b4)
        v_list = v_arr.tolist()          # Python ints -- faster iteration

        for v in v_list:
            total_tested += 1
            if gmpy2.is_prime(v):
                fi_primes_set.add(v)
                if gmpy2.is_prime(v - 2) or gmpy2.is_prime(v + 2):
                    fi_twins_set.add(v)

        if b % 50 == 0:
            el = perf_counter() - t0
            print(f"  b={b:>4}/{b_max}  tested={total_tested:>12,}  "
                  f"primes={len(fi_primes_set):>8,}  "
                  f"twins={len(fi_twins_set):>6,}  ({el:.0f}s)")

    t1 = perf_counter()

    fi_primes = np.array(sorted(fi_primes_set), dtype=np.int64)
    fi_twins = np.array(sorted(fi_twins_set), dtype=np.int64)
    n_primes = len(fi_primes)
    n_twins = len(fi_twins)

    print()
    print("=" * 60)
    print("GENERATION COMPLETE")
    print("=" * 60)
    print(f"Values tested      : {total_tested:,}")
    print(f"F-I primes found   : {n_primes:,}")
    print(f"F-I twins found    : {n_twins:,}")
    print(f"Twin fraction      : {100 * n_twins / max(n_primes, 1):.2f}%")
    print(f"Time               : {t1 - t0:.1f}s")

    # ---- growth-rate fits ---------------------------------------------------

    def fit_growth(vals, label, expected_beta):
        n = len(vals)
        if n < 200:
            print(f"  {label}: only {n} values -- skipping fit")
            return None

        x = vals.astype(np.float64)
        count = np.arange(1, n + 1, dtype=np.float64)

        cutoff = max(1e6, x[n // 10])
        mask = x > cutoff
        xf, cf = x[mask], count[mask]
        if len(xf) < 100:
            print(f"  {label}: too few above cutoff -- skipping fit")
            return None

        lx = np.log(xf)
        lc = np.log(cf)
        llx = np.log(lx)

        A = np.column_stack([np.ones_like(lx), lx, llx])
        coeffs, _, _, _ = np.linalg.lstsq(A, lc, rcond=None)
        const, alpha, beta = coeffs

        print(f"  {label}:")
        print(f"    alpha (x exponent)  = {alpha:.4f}  (predicted 0.7500)")
        print(f"    beta  (log corr)    = {beta:.4f}  (predicted {expected_beta:.1f})")
        print(f"    C                   = {np.exp(const):.6f}")
        return alpha, beta, np.exp(const)

    print()
    print("Growth-rate fits  [log count = a + alpha*log x + beta*log(log x)]")
    print("-" * 60)
    res_p = fit_growth(fi_primes, "F-I primes", -1.0)
    res_t = fit_growth(fi_twins, "F-I twins", -2.0)
    print("=" * 60)

    # ---- plots --------------------------------------------------------------
    print("\nGenerating plots ...")

    # helper: subsampled arrays
    def sub(arr, n=5000):
        step = max(1, len(arr) // n)
        return arr[::step]

    # Plot 1 -- log-log cumulative counts
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))

    x_p = fi_primes.astype(np.float64)
    c_p = np.arange(1, n_primes + 1, dtype=np.float64)

    ax = axes[0]
    ax.plot(sub(x_p), sub(c_p), "b.", ms=1, alpha=0.4, label="Data")
    if res_p:
        al, be, C = res_p
        xr = np.logspace(np.log10(x_p[0]), np.log10(x_p[-1]), 300)
        ax.plot(xr, C * xr**al * np.log(xr)**be, "r-", lw=1.5,
                label=f"Fit: x^{{{al:.3f}}} (ln x)^{{{be:.2f}}}")
        # predicted shape scaled to endpoint
        yp = xr**0.75 / np.log(xr)
        sc = c_p[-1] / (x_p[-1]**0.75 / np.log(x_p[-1]))
        ax.plot(xr, sc * yp, "g--", lw=1, alpha=0.6,
                label="x^0.75 / ln x (scaled)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("x"); ax.set_ylabel("Count")
    ax.set_title(f"F-I primes  (n = {n_primes:,})")
    ax.legend(fontsize=8)

    x_t = fi_twins.astype(np.float64)
    c_t = np.arange(1, n_twins + 1, dtype=np.float64)

    ax = axes[1]
    ax.plot(sub(x_t), sub(c_t), "b.", ms=1, alpha=0.4, label="Data")
    if res_t:
        al, be, C = res_t
        xr = np.logspace(np.log10(max(x_t[0], 10)), np.log10(x_t[-1]), 300)
        ax.plot(xr, C * xr**al * np.log(xr)**be, "r-", lw=1.5,
                label=f"Fit: x^{{{al:.3f}}} (ln x)^{{{be:.2f}}}")
        yp = xr**0.75 / np.log(xr)**2
        sc = c_t[-1] / (x_t[-1]**0.75 / np.log(x_t[-1])**2)
        ax.plot(xr, sc * yp, "g--", lw=1, alpha=0.6,
                label="x^0.75 / (ln x)^2 (scaled)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("x"); ax.set_ylabel("Count")
    ax.set_title(f"F-I twins  (n = {n_twins:,})")
    ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "fi_growth.png", dpi=150)
    print(f"  saved  output/fi_growth.png")

    # Plot 2 -- convergence of normalized counts
    fig2, axes2 = plt.subplots(1, 2, figsize=(14, 5))

    # primes: count * log(x) / x^{3/4}
    ax = axes2[0]
    norm_p = c_p * np.log(x_p) / x_p**0.75
    ax.plot(sub(x_p), sub(norm_p), "b.", ms=1, alpha=0.25)
    if n_primes > 1000:
        w = max(1, n_primes // 200)
        sm = np.convolve(norm_p, np.ones(w) / w, mode="valid")
        sx = x_p[w // 2 : w // 2 + len(sm)]
        ax.plot(sub(sx, 2000), sub(sm, 2000), "r-", lw=1, label="Smoothed")
        ax.legend()
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("count * ln(x) / x^{3/4}")
    ax.set_title("F-I primes -- normalized (should stabilise)")

    # twins: count * (log x)^2 / x^{3/4}
    ax = axes2[1]
    norm_t = c_t * np.log(x_t)**2 / x_t**0.75
    ax.plot(sub(x_t), sub(norm_t), "b.", ms=1, alpha=0.25)
    if n_twins > 200:
        w = max(1, n_twins // 100)
        sm = np.convolve(norm_t, np.ones(w) / w, mode="valid")
        sx = x_t[w // 2 : w // 2 + len(sm)]
        ax.plot(sub(sx, 2000), sub(sm, 2000), "r-", lw=1, label="Smoothed")
        ax.legend()
    ax.set_xscale("log")
    ax.set_xlabel("x")
    ax.set_ylabel("count * (ln x)^2 / x^{3/4}")
    ax.set_title("F-I twins -- normalized (should stabilise)")

    fig2.tight_layout()
    fig2.savefig(OUTPUT / "fi_convergence.png", dpi=150)
    print(f"  saved  output/fi_convergence.png")

    plt.close("all")

    np.savez(OUTPUT / "fi_data.npz",
             fi_primes=fi_primes, fi_twins=fi_twins)
    print(f"  saved  output/fi_data.npz")

    t_end = perf_counter()
    print(f"\nTotal elapsed: {t_end - t0:.1f}s")


if __name__ == "__main__":
    main()
