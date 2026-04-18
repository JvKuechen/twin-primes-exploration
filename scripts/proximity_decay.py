"""
Extended proximity-decay experiment for the Hecke angular correlation.

hecke_separation_test.py found a 0.81 correlation at k=2 which was explained
as a proximity effect since k in {4,6,8,10,12} gave comparable values.

This script extends the gap sweep to k up to 500 and fits the decay curve
C(k) = A * k^{-alpha} + B. The question: does k=2 sit on the fitted curve,
or is there an offset of the form C(2) = C_fit(2) + delta with delta > noise?

If delta > 0 significantly, that is residual twin-specific structure after
removing the proximity effect.
If delta fits the decay curve, the adversarial ruling stands.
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


def find_norm_rep(p):
    d_max = int(np.sqrt(p / 2)) + 1
    for d in range(0, d_max + 1):
        rem = p - 2 * d * d
        if rem < 0:
            break
        c = int(gmpy2.isqrt(rem))
        if c * c == rem and c > 0:
            return (c, d)
    return None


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
    print("PROXIMITY DECAY EXTENDED SWEEP")
    print("=" * 60)

    print(f"\nSieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 600)

    # Primes p = 1 or 3 mod 8 with norm representation
    print("Finding primes p = 1 or 3 mod 8 with norm reps ...")
    primes_split = []
    angles = []
    reps = []
    for p in range(3, LIMIT):
        if not is_prime[p]:
            continue
        if p % 8 not in (1, 3):
            continue
        rep = find_norm_rep(p)
        if rep is None:
            continue
        c, d = rep
        theta = np.arctan2(d * np.sqrt(2), c)
        primes_split.append(p)
        angles.append(theta)
        reps.append(rep)

    n_total = len(primes_split)
    print(f"  {n_total:,} primes total")

    print("\nSweeping gaps k = 2, 4, 6, ..., 500 ...")
    ks = list(range(2, 502, 2))
    corrs = []
    counts = []
    for k in ks:
        corr_sum = 0.0
        count = 0
        for i, p in enumerate(primes_split):
            pk = p + k
            if pk >= LIMIT:
                break
            if not is_prime[pk]:
                continue
            if pk % 8 not in (1, 3):
                continue
            rep_k = find_norm_rep(pk)
            if rep_k is None:
                continue
            c1, d1 = reps[i]
            c2, d2 = rep_k
            sp1 = np.sqrt(p)
            sp2 = np.sqrt(pk)
            corr = (c1*c2 + 2*d1*d2) / (sp1 * sp2)
            corr_sum += corr
            count += 1
        if count > 0:
            corrs.append(corr_sum / count)
            counts.append(count)
        else:
            corrs.append(np.nan)
            counts.append(0)
    corrs = np.array(corrs)
    counts = np.array(counts)
    ks_arr = np.array(ks, dtype=float)

    # Fit assumption: C(k) ~ A / sqrt(k) + B.
    # Rationale: the angle theta = arctan(d*sqrt(2)/c) for p = c^2 + 2d^2
    # varies smoothly in p with local scale dtheta/dp ~ 1/sqrt(p).
    # The correlation between theta(p) and theta(p+k) degrades like
    # the angular separation over gap k, which scales as k/p for large p,
    # averaging to 1/sqrt(k) times a constant that absorbs the p-distribution.
    # The fitted alpha = 1/2 is a first approximation; if residuals show
    # systematic slope, a free-alpha fit would be the next step.
    finite = np.isfinite(corrs) & (counts > 100)
    # Exclude k=2 from the fit to test it against the extrapolation.
    fit_mask = finite & (ks_arr >= 4)
    X = 1.0 / np.sqrt(ks_arr[fit_mask])
    Y = corrs[fit_mask]
    # Weight by sqrt(count) to reflect sample size variance
    W = np.sqrt(counts[fit_mask].astype(float))
    # Fit Y = A*X + B with weights
    A_mat = np.vstack([X * W, W]).T
    b_vec = Y * W
    (A_fit, B_fit), *_ = np.linalg.lstsq(A_mat, b_vec, rcond=None)

    print("\nFit (excluding k=2):")
    print(f"  C(k) ~ {A_fit:.4f} / sqrt(k) + {B_fit:.4f}")

    # Residuals
    pred_all = A_fit / np.sqrt(ks_arr) + B_fit
    resid = corrs - pred_all
    # Per-gap standard error: assume noise scales like 1/sqrt(count)
    sigma_est = np.nanstd(resid[fit_mask]) * np.sqrt(np.nanmean(counts[fit_mask]))
    sigma_k = np.where(counts > 0, sigma_est / np.sqrt(counts), np.inf)

    k2_idx = 0
    print(f"\nAt k=2:")
    print(f"  observed    = {corrs[k2_idx]:.6f}  (n={counts[k2_idx]:,})")
    print(f"  predicted   = {pred_all[k2_idx]:.6f}")
    print(f"  residual    = {resid[k2_idx]:+.6f}")
    print(f"  sigma est   = {sigma_k[k2_idx]:.6f}")
    z2 = resid[k2_idx] / sigma_k[k2_idx] if sigma_k[k2_idx] > 0 else np.nan
    print(f"  z-score     = {z2:+.2f}")

    # Also report a few other gaps for context
    for i in [1, 2, 4, 9, 24, 49, 99]:
        if i < len(ks):
            k = ks[i]
            print(f"  k={k:>3}: obs={corrs[i]:+.6f}  pred={pred_all[i]:+.6f}  "
                  f"resid={resid[i]:+.6f}  z={resid[i]/max(sigma_k[i],1e-12):+.2f}")

    # Save data
    np.savez(OUTPUT / "proximity_decay_data.npz",
             ks=ks_arr, corrs=corrs, counts=counts,
             pred=pred_all, A_fit=A_fit, B_fit=B_fit, sigma_k=sigma_k)

    # Plot
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    ax = axes[0]
    ax.plot(ks_arr[finite], corrs[finite], "o", ms=3, color="steelblue",
            alpha=0.6, label="measured")
    ks_smooth = np.linspace(2, 500, 500)
    pred_smooth = A_fit / np.sqrt(ks_smooth) + B_fit
    ax.plot(ks_smooth, pred_smooth, "r-",
            label=f"fit: {A_fit:.3f}/sqrt(k) + {B_fit:.3f}")
    ax.plot([2], [corrs[0]], "o", ms=10, color="red",
            label=f"k=2 (z={z2:+.2f})")
    ax.set_xlabel("gap k")
    ax.set_ylabel("mean Re(chi correlation)")
    ax.set_title("Correlation vs. gap (power-law fit)")
    ax.legend(fontsize=9)
    ax.set_xscale("log")

    ax = axes[1]
    ax.plot(ks_arr[finite], resid[finite], "o", ms=3, color="steelblue",
            alpha=0.6, label="residual")
    ax.axhline(0, color="k", lw=0.5)
    ax.plot([2], [resid[0]], "o", ms=10, color="red",
            label=f"k=2 residual = {resid[0]:+.4f}")
    ax.set_xlabel("gap k")
    ax.set_ylabel("residual: observed - fit")
    ax.set_title("Residuals from 1/sqrt(k) decay")
    ax.legend(fontsize=9)

    fig.tight_layout()
    fig.savefig(OUTPUT / "proximity_decay.png", dpi=150)
    print(f"\nsaved output/proximity_decay.png")
    plt.close("all")

    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
