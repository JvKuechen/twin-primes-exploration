"""
Singular series analysis for Friedlander-Iwaniec twin primes.

Computes the THEORETICAL prediction for the v-2 vs v+2 asymmetry from
first principles using local factors at each small prime q.

For v = a^2 + b^4 (an F-I prime), the key insight is that the residue
distribution of v mod q is non-uniform. Some residue classes are
impossible (e.g., v mod 5 is never 3), which means the sieve at q
kills different fractions of v-2 vs v+2 candidates.

Output:
  - Predicted vs observed v-2/v+2 ratio
  - Predicted vs observed twin rates per (a mod 30, b mod 30) class
  - Scatter plot: output/fi_singular_series.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
DATA = OUTPUT / "fi_deep_data.npz"
MODULUS = 30  # congruence classes (a mod 30, b mod 30)
Q_MAX = 100  # use primes up to this


def small_primes(limit):
    """Return list of primes up to limit."""
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit**0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i in range(2, limit + 1) if sieve[i]]


def residue_distribution(q):
    """Compute count of (a,b) pairs giving each residue of a^2+b^4 mod q."""
    counts = np.zeros(q, dtype=np.int64)
    for a in range(q):
        a2 = (a * a) % q
        for b in range(q):
            v = (a2 + pow(b, 4, q)) % q
            counts[v] += 1
    return counts


def residue_distribution_constrained(q, a_res, b_res, mod):
    """Residue distribution of a^2+b^4 mod q, restricted to a=a_res mod M, b=b_res mod M.

    We iterate a over 0..lcm(q,mod)-1 with a = a_res mod mod,
    and b similarly.
    """
    from math import gcd
    lcm = (q * mod) // gcd(q, mod)
    counts = np.zeros(q, dtype=np.int64)
    for a in range(lcm):
        if a % mod != a_res:
            continue
        a2 = (a * a) % q
        for b in range(lcm):
            if b % mod != b_res:
                continue
            v = (a2 + pow(b, 4, q)) % q
            counts[v] += 1
    return counts


def survival_fractions(counts, q):
    """Given residue distribution counts at prime q, compute survival fractions.

    For v-2 twin: v is prime and v-2 is prime.
      Sieve condition at q: v != 0 mod q AND v-2 != 0 mod q (i.e. v != 2 mod q).
    For v+2 twin: v is prime and v+2 is prime.
      Sieve condition at q: v != 0 mod q AND v+2 != 0 mod q (i.e. v != q-2 mod q).

    Returns (surv_minus, surv_plus, total).
    """
    total = int(counts.sum())
    surv_minus = 0
    surv_plus = 0
    for r in range(q):
        w = int(counts[r])
        # v-2 twin: need v != 0 and v-2 != 0 mod q
        if r != 0 and (r - 2) % q != 0:
            surv_minus += w
        # v+2 twin: need v != 0 and v+2 != 0 mod q
        if r != 0 and (r + 2) % q != 0:
            surv_plus += w
    return surv_minus, surv_plus, total


def compute_global_asymmetry(primes_list):
    """Compute predicted v+2 / v-2 ratio from product of local factors."""
    print("=" * 60)
    print("PART 1: Global v-2 vs v+2 asymmetry from singular series")
    print("=" * 60)

    cum_ratio = 1.0
    print(f"\n{'q':>5}  {'sm':>6} {'sp':>6} {'local':>8} {'cumul':>8}")
    print("-" * 40)

    for q in primes_list:
        if q == 2:
            continue  # q=2 is special: v is always odd (a,b parity constraint)
        counts = residue_distribution(q)
        sm, sp, total = survival_fractions(counts, q)
        if sm == 0:
            print(f"{q:>5}  {sm:>6} {sp:>6}  {'inf':>8}  {'inf':>8}")
            continue
        local_ratio = sp / sm
        cum_ratio *= local_ratio
        print(f"{q:>5}  {sm:>6} {sp:>6}  {local_ratio:>8.4f}  {cum_ratio:>8.4f}")

    pred_plus_frac = cum_ratio / (1.0 + cum_ratio)
    pred_minus_frac = 1.0 / (1.0 + cum_ratio)

    print(f"\nCumulative v+2/v-2 ratio: {cum_ratio:.4f}")
    print(f"Predicted v+2 fraction:   {pred_plus_frac:.4f}")
    print(f"Predicted v-2 fraction:   {pred_minus_frac:.4f}")

    return cum_ratio, pred_plus_frac, pred_minus_frac


def compute_class_rates(primes_list):
    """Compute predicted twin rate per (a mod 30, b mod 30) class.

    For each class, the singular series product gives a relative twin rate.
    We compute separate products for v-2 and v+2, then sum.
    """
    print("\n" + "=" * 60)
    print("PART 2: Twin rate by (a mod 30, b mod 30) congruence class")
    print("=" * 60)

    M = MODULUS

    # Precompute residue distributions per class per prime
    # For the "random" baseline, we need the Hardy-Littlewood twin constant
    # contribution from each prime. For random n:
    #   P(n != 0 and n+/-2 != 0 mod q) = (q-2)/q
    # The F-I local factor is:
    #   f(q, class) = (surv_class / total_class) / ((q-2)/q)
    # Product over q gives the relative twin rate for that class.

    # We compute separate products for v-2 and v+2 twins.
    pred_minus = np.ones((M, M), dtype=np.float64)
    pred_plus = np.ones((M, M), dtype=np.float64)

    # Track which classes are valid (have nonzero v values possible)
    valid = np.ones((M, M), dtype=bool)

    # First check: which (a mod 30, b mod 30) classes produce odd v?
    # v = a^2 + b^4. For v to be prime (>2), v must be odd.
    # a^2 + b^4 is odd iff a and b have different parity.
    # So valid classes have (a_res % 2) != (b_res % 2).
    # Actually: a^2 is even iff a is even, b^4 is even iff b is even.
    # a^2 + b^4 odd iff exactly one of a,b is even.
    for ar in range(M):
        for br in range(M):
            if (ar % 2) == (br % 2):
                valid[ar, br] = False

    for q in primes_list:
        if q == 2:
            continue
        random_surv = (q - 2.0) / q
        if random_surv == 0:
            continue

        for ar in range(M):
            if not any(valid[ar, :]):
                continue
            for br in range(M):
                if not valid[ar, br]:
                    continue
                counts = residue_distribution_constrained(q, ar, br, M)
                sm, sp, total = survival_fractions(counts, q)
                if total == 0:
                    valid[ar, br] = False
                    continue
                frac_m = sm / total
                frac_p = sp / total
                factor_m = frac_m / random_surv if random_surv > 0 else 0
                factor_p = frac_p / random_surv if random_surv > 0 else 0
                pred_minus[ar, br] *= factor_m
                pred_plus[ar, br] *= factor_p

    # Total predicted rate is proportional to pred_minus + pred_plus
    pred_total = np.where(valid, pred_minus + pred_plus, 0.0)

    return pred_minus, pred_plus, pred_total, valid


def load_observed():
    """Load observed data from fi_deep_data.npz."""
    print(f"\nLoading {DATA} ...")
    d = np.load(DATA)
    primes = d["primes"]
    a_vals = d["a_vals"]
    b_vals = d["b_vals"]
    is_twin = d["is_twin"]
    twin_types = d["twin_types"]

    n_primes = len(primes)
    n_twins = int(is_twin.sum())

    # Asymmetry counts
    tt_twin = twin_types[is_twin]
    n_lo = int(np.sum((twin_types & 1) > 0))   # v-2 (includes both)
    n_hi = int(np.sum((twin_types & 2) > 0))   # v+2 (includes both)
    n_lo_only = int(np.sum(twin_types == 1))
    n_hi_only = int(np.sum(twin_types == 2))
    n_both = int(np.sum(twin_types == 3))

    print(f"  {n_primes:,} F-I primes, {n_twins:,} twins")
    print(f"  v-2 twins: {n_lo:,} ({100*n_lo/n_twins:.1f}%)")
    print(f"  v+2 twins: {n_hi:,} ({100*n_hi/n_twins:.1f}%)")
    print(f"  Both:      {n_both:,}")

    obs_plus_frac = n_hi / n_twins
    obs_minus_frac = n_lo / n_twins

    return (primes, a_vals, b_vals, is_twin, twin_types,
            obs_minus_frac, obs_plus_frac)


def compute_observed_class_rates(a_vals, b_vals, is_twin, twin_types):
    """Compute observed twin rates per (a mod 30, b mod 30) class."""
    M = MODULUS
    am = a_vals % M
    bm = b_vals % M

    obs_count = np.zeros((M, M), dtype=np.int64)
    obs_twins = np.zeros((M, M), dtype=np.int64)
    obs_minus = np.zeros((M, M), dtype=np.int64)
    obs_plus = np.zeros((M, M), dtype=np.int64)

    for ar in range(M):
        for br in range(M):
            mask = (am == ar) & (bm == br)
            obs_count[ar, br] = int(mask.sum())
            obs_twins[ar, br] = int((mask & is_twin).sum())
            obs_minus[ar, br] = int((mask & ((twin_types & 1) > 0)).sum())
            obs_plus[ar, br] = int((mask & ((twin_types & 2) > 0)).sum())

    with np.errstate(divide="ignore", invalid="ignore"):
        obs_rate = np.where(obs_count > 0, obs_twins / obs_count, 0.0)
    return obs_count, obs_twins, obs_rate, obs_minus, obs_plus


def compare_and_report(pred_minus, pred_plus, pred_total, valid,
                       obs_count, obs_twins, obs_rate, obs_minus_arr, obs_plus_arr,
                       pred_minus_frac, pred_plus_frac,
                       obs_minus_frac, obs_plus_frac):
    """Print comparison of predicted vs observed."""
    M = MODULUS

    print("\n" + "=" * 60)
    print("PART 3: Predicted vs Observed comparison")
    print("=" * 60)

    # -- Global asymmetry --
    print("\n--- Global v-2 vs v+2 asymmetry ---")
    print(f"  {'':>20} {'Predicted':>10} {'Observed':>10}")
    print(f"  {'v-2 fraction':>20} {pred_minus_frac:>10.4f} {obs_minus_frac:>10.4f}")
    print(f"  {'v+2 fraction':>20} {pred_plus_frac:>10.4f} {obs_plus_frac:>10.4f}")
    print(f"  {'v+2/v-2 ratio':>20} {pred_plus_frac/pred_minus_frac:>10.4f} "
          f"{obs_plus_frac/obs_minus_frac:>10.4f}")

    # -- Per-class comparison --
    # Collect valid classes with enough data
    classes = []
    for ar in range(M):
        for br in range(M):
            if valid[ar, br] and obs_count[ar, br] >= 100:
                classes.append((ar, br))

    pred_rates = []
    obs_rates = []
    for ar, br in classes:
        pred_rates.append(pred_total[ar, br])
        obs_rates.append(obs_rate[ar, br])

    pred_rates = np.array(pred_rates)
    obs_rates = np.array(obs_rates)

    # Normalize predicted to same mean as observed
    if len(pred_rates) > 0 and pred_rates.mean() > 0:
        scale = obs_rates.mean() / pred_rates.mean()
        pred_scaled = pred_rates * scale
    else:
        pred_scaled = pred_rates

    # Correlation
    if len(pred_rates) > 1:
        corr = np.corrcoef(pred_scaled, obs_rates)[0, 1]
    else:
        corr = 0.0

    print(f"\n--- Per-class twin rates (mod {M}) ---")
    print(f"  Valid classes with >= 100 primes: {len(classes)}")
    print(f"  Pearson correlation (pred vs obs): {corr:.4f}")

    # Report tier structure
    unique_pred = np.unique(np.round(pred_scaled, 6))
    nonzero_tiers = unique_pred[unique_pred > 1e-10]
    print(f"  Distinct predicted rate tiers: {len(nonzero_tiers)}")
    for tier_val in sorted(nonzero_tiers):
        n_in = int(np.sum(np.abs(pred_scaled - tier_val) < 1e-5))
        obs_in = obs_rates[np.abs(pred_scaled - tier_val) < 1e-5]
        print(f"    tier {tier_val:.5f}: {n_in} classes, "
              f"obs mean={obs_in.mean():.5f} +/- {obs_in.std():.5f}")

    # Top 10 predicted sweet spots
    order = np.argsort(-pred_scaled)
    print(f"\n  Top 10 predicted sweet spots:")
    print(f"  {'a%30':>5} {'b%30':>5}  {'pred':>8} {'obs':>8} {'n_primes':>9} {'n_twins':>8}")
    for i in order[:10]:
        ar, br = classes[i]
        print(f"  {ar:>5} {br:>5}  {pred_scaled[i]:>8.5f} {obs_rates[i]:>8.5f} "
              f"{obs_count[ar, br]:>9,} {obs_twins[ar, br]:>8,}")

    # Top 10 observed sweet spots
    order_obs = np.argsort(-obs_rates)
    print(f"\n  Top 10 observed sweet spots:")
    print(f"  {'a%30':>5} {'b%30':>5}  {'pred':>8} {'obs':>8} {'n_primes':>9} {'n_twins':>8}")
    for i in order_obs[:10]:
        ar, br = classes[i]
        print(f"  {ar:>5} {br:>5}  {pred_scaled[i]:>8.5f} {obs_rates[i]:>8.5f} "
              f"{obs_count[ar, br]:>9,} {obs_twins[ar, br]:>8,}")

    # Residuals
    residuals = obs_rates - pred_scaled
    rms = np.sqrt(np.mean(residuals**2))
    max_resid = np.max(np.abs(residuals))
    print(f"\n  RMS residual:  {rms:.6f}")
    print(f"  Max residual:  {max_resid:.6f}")
    print(f"  Obs mean rate: {obs_rates.mean():.6f}")
    print(f"  Relative RMS:  {rms/obs_rates.mean():.4f}")

    # Verdict
    print("\n--- Verdict ---")
    if corr > 0.99:
        print("  The singular series FULLY explains the observed twin rates.")
        print("  Correlation > 0.99 -- local sieve effects account for all")
        print("  variation across congruence classes.")
    elif corr > 0.95:
        print("  The singular series explains MOST of the variation (corr > 0.95).")
        print("  Small residuals may be statistical noise or higher-order effects.")
    elif corr > 0.80:
        print("  The singular series captures the main structure (corr > 0.80)")
        print("  but there are significant residuals worth investigating.")
    else:
        print(f"  The singular series only partially explains the data (corr = {corr:.3f}).")
        print("  Other effects beyond local sieve factors are at play.")

    explains_asymmetry = abs(pred_plus_frac - obs_plus_frac) < 0.02
    if explains_asymmetry:
        print(f"\n  The 68/32 asymmetry IS explained by the singular series.")
        print(f"  (Predicted {pred_plus_frac:.3f} vs observed {obs_plus_frac:.3f})")
    else:
        print(f"\n  The asymmetry is NOT fully explained by the singular series.")
        print(f"  (Predicted {pred_plus_frac:.3f} vs observed {obs_plus_frac:.3f})")
        print(f"  Gap of {abs(pred_plus_frac - obs_plus_frac):.3f} remains.")

    return classes, pred_scaled, obs_rates, corr


def make_plot(classes, pred_scaled, obs_rates, corr):
    """Scatter plot of predicted vs observed twin rates."""
    print("\nGenerating plot ...")

    fig, ax = plt.subplots(figsize=(8, 8))

    ax.scatter(pred_scaled, obs_rates, s=8, alpha=0.4, color="steelblue",
               edgecolors="none")

    # y=x reference
    lo = min(pred_scaled.min(), obs_rates.min()) * 0.9
    hi = max(pred_scaled.max(), obs_rates.max()) * 1.1
    ax.plot([lo, hi], [lo, hi], "r--", lw=1.5, label="y = x", zorder=5)

    # Linear fit
    if len(pred_scaled) > 2:
        coeffs = np.polyfit(pred_scaled, obs_rates, 1)
        x_fit = np.linspace(lo, hi, 100)
        y_fit = np.polyval(coeffs, x_fit)
        ax.plot(x_fit, y_fit, "g-", lw=1, alpha=0.7,
                label=f"fit: {coeffs[0]:.3f}x + {coeffs[1]:.6f}")

    ax.set_xlabel("Predicted twin rate (singular series, scaled)", fontsize=11)
    ax.set_ylabel("Observed twin rate", fontsize=11)
    ax.set_title(f"F-I Twin Rate: Predicted vs Observed (mod {MODULUS})\n"
                 f"Pearson r = {corr:.4f}, {len(classes)} classes",
                 fontsize=12)
    ax.legend(fontsize=9)
    ax.set_aspect("equal", adjustable="datalim")
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    outpath = OUTPUT / "fi_singular_series.png"
    fig.savefig(outpath, dpi=150)
    plt.close(fig)
    print(f"  Saved {outpath}")


def main():
    t0 = perf_counter()
    OUTPUT.mkdir(exist_ok=True)

    primes_list = small_primes(Q_MAX)
    print(f"Using {len(primes_list)} primes up to {Q_MAX}: "
          f"{primes_list[:5]}...{primes_list[-3:]}")

    # Part 1: global asymmetry
    cum_ratio, pred_plus_frac, pred_minus_frac = compute_global_asymmetry(primes_list)

    # Load observed data
    (primes, a_vals, b_vals, is_twin, twin_types,
     obs_minus_frac, obs_plus_frac) = load_observed()

    # Part 2: per-class rates
    print("\nComputing per-class singular series products (this may take a minute) ...")
    t1 = perf_counter()
    pred_minus, pred_plus, pred_total, valid = compute_class_rates(primes_list)
    t2 = perf_counter()
    print(f"  Done in {t2 - t1:.1f}s")

    # Observed per-class rates
    print("Computing observed per-class rates ...")
    obs_count, obs_twins, obs_rate, obs_minus_arr, obs_plus_arr = \
        compute_observed_class_rates(a_vals, b_vals, is_twin, twin_types)

    # Part 3: comparison
    classes, pred_scaled, obs_rates, corr = compare_and_report(
        pred_minus, pred_plus, pred_total, valid,
        obs_count, obs_twins, obs_rate, obs_minus_arr, obs_plus_arr,
        pred_minus_frac, pred_plus_frac,
        obs_minus_frac, obs_plus_frac)

    # Part 4: plot
    make_plot(classes, pred_scaled, obs_rates, corr)

    print(f"\nTotal elapsed: {perf_counter() - t0:.1f}s")


if __name__ == "__main__":
    main()
