"""
Tasks 15+18: Circle method decomposition + stereographic rescaling.

CIRCLE METHOD: The twin prime count equals
  integral_0^1 |S(alpha)|^2 * e(-2*alpha) d(alpha)
where S(alpha) = sum_{p prime} e(p*alpha).

Peaks in |S(alpha)|^2 near alpha = a/q (rational with small q) are
the "major arcs" -- they carry the predicted main term.  Everywhere
else is "minor arcs" -- these must be small for H-L to hold.

STEREOGRAPHIC RESCALING: Map each twin prime p to angle
  theta = 2*pi * li_2(p) / li_2(N)
where li_2(p) = C_2 * integral_2^p dt/(log t)^2 is the H-L prediction.
If H-L is accurate, these angles are uniformly spaced.
Deviations = micro-level H-L error.

Output:
  output/circle_method.png
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")
LIMIT = 10**8


def sieve_primes(limit):
    ip = np.ones(limit, dtype=np.bool_)
    ip[0] = ip[1] = False
    ip[4::2] = False
    for i in range(3, int(limit**0.5) + 1, 2):
        if ip[i]:
            ip[i * i :: 2 * i] = False
    return ip


def compute_S(primes, alphas, chunk_size=20):
    """Compute S(alpha) = sum_p e(p * alpha) in chunks."""
    p = primes.astype(np.float64)
    n_alpha = len(alphas)
    S = np.zeros(n_alpha, dtype=np.complex128)

    for start in range(0, n_alpha, chunk_size):
        end = min(start + chunk_size, n_alpha)
        a_chunk = alphas[start:end]
        phases = 2 * np.pi * np.outer(p, a_chunk)
        S[start:end] = np.sum(np.exp(1j * phases), axis=0)

    return S


def li2_cumulative(twin_primes, C2):
    """Compute H-L predicted cumulative count at each twin prime.
    li_2(p) = C_2 * integral_2^p dt / (log t)^2, approximated."""
    # Use the fact that integral_2^p dt/(log t)^2 ≈ sum of 1/(log t)^2
    # But more accurately: use the running integral
    p = twin_primes.astype(np.float64)
    # Piecewise: for each twin prime p_j, li_2(p_j) ≈ C_2 * sum_{k=1}^{j} 1
    # No -- the H-L prediction is the integral, not the count.
    # Actually, the predicted count up to p is:
    # pi_2(p) ~ 2 * C_2 * integral_2^p dt / (log t)^2
    # We can compute this numerically at each twin prime.

    # Use trapezoidal rule on a fine grid
    grid = np.linspace(2, float(p[-1]), 500000)
    integrand = 1.0 / np.log(grid)**2
    cum_integral = np.cumsum(integrand) * (grid[1] - grid[0])

    # Interpolate to get li_2 at each twin prime
    li2_at_twins = np.interp(p, grid, cum_integral)
    li2_at_twins *= 2 * C2  # full H-L constant
    return li2_at_twins


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Sieve and find twin primes
    print(f"Sieving up to {LIMIT:,} ...")
    is_prime = sieve_primes(LIMIT + 3)
    twin_mask = is_prime[:-2] & is_prime[2:]
    twins = np.nonzero(twin_mask[:LIMIT])[0]
    twins = twins[twins >= 3]
    n_twin = len(twins)
    print(f"  {n_twin:,} twin pairs")

    # ================================================================
    # PART 1: Circle Method -- |S(alpha)|^2 structure
    # ================================================================
    print("\n--- Circle Method ---")

    # Compute S(alpha) at a grid focused on small-denominator rationals
    # Major arcs: alpha near a/q for q = 1..6
    # Also a uniform grid for the minor arcs

    # Uniform grid (coarse)
    n_uniform = 2000
    alphas_uniform = np.linspace(0, 1, n_uniform, endpoint=False)

    # Use a subsample of twin primes for speed
    n_sub = min(100000, n_twin)
    rng = np.random.default_rng(42)
    twin_sub = np.sort(rng.choice(twins, n_sub, replace=False))

    print(f"  Computing S(alpha) at {n_uniform} points "
          f"(using {n_sub:,} twin primes) ...")
    S_twin = compute_S(twin_sub, alphas_uniform, chunk_size=25)
    power_twin = np.abs(S_twin)**2
    t1 = perf_counter()
    print(f"  done ({t1-t0:.1f}s)")

    # Also compute for all primes (subsample)
    all_primes = np.nonzero(is_prime[:LIMIT])[0]
    all_primes = all_primes[all_primes > 2]
    n_all_sub = min(100000, len(all_primes))
    all_sub = np.sort(rng.choice(all_primes, n_all_sub, replace=False))

    print(f"  Computing S(alpha) for all primes subsample ...")
    S_all = compute_S(all_sub, alphas_uniform, chunk_size=25)
    power_all = np.abs(S_all)**2
    t2 = perf_counter()
    print(f"  done ({t2-t1:.1f}s)")

    # Identify major arc peaks
    print(f"\n  Major arc peaks in |S_twin(alpha)|^2:")
    print(f"  {'alpha':>10} {'~a/q':>10} {'|S|^2':>12} {'relative':>10}")

    # Check near each a/q
    for q in range(1, 13):
        for a in range(q):
            if a == 0 and q > 1:
                continue
            target = a / q
            # Find closest grid point
            idx = np.argmin(np.abs(alphas_uniform - target))
            pwr = power_twin[idx]
            if pwr > n_sub * 2:  # significant peak
                print(f"  {alphas_uniform[idx]:>10.6f} {a:>3}/{q:<3}   "
                      f"{pwr:>12.0f} {pwr/n_sub:>10.1f}x")

    # Minor arc level
    # Exclude points near a/q for q <= 10
    minor_mask = np.ones(n_uniform, dtype=bool)
    for q in range(1, 11):
        for a in range(q + 1):
            target = a / q
            minor_mask &= np.abs(alphas_uniform - target) > 0.005
    minor_power = power_twin[minor_mask]
    major_power = power_twin[~minor_mask]

    print(f"\n  Major arc mean |S|^2: {major_power.mean():,.0f}")
    print(f"  Minor arc mean |S|^2: {minor_power.mean():,.0f}")
    print(f"  Ratio major/minor:    {major_power.mean()/minor_power.mean():.1f}x")
    print(f"  Minor arc max |S|^2:  {minor_power.max():,.0f}")

    # ================================================================
    # PART 2: Stereographic/Log Rescaling
    # ================================================================
    print("\n--- Stereographic Rescaling ---")

    C2 = 0.66016235  # twin prime constant (computed earlier)

    # Compute H-L predicted cumulative count at each twin prime
    print("  Computing H-L predicted positions ...")
    li2_vals = li2_cumulative(twins, C2)
    li2_max = li2_vals[-1]

    # Map to circle: angle = 2*pi * li2(p) / li2(N)
    theta_hl = 2 * np.pi * li2_vals / li2_max

    # For comparison: uniform spacing (rank-based)
    theta_rank = 2 * np.pi * np.arange(n_twin) / n_twin

    # The deviation: theta_hl - theta_rank measures H-L error
    deviation = theta_hl - theta_rank

    # Wrap to [-pi, pi]
    deviation = (deviation + np.pi) % (2 * np.pi) - np.pi

    print(f"  H-L predicted total: {li2_max:,.0f}")
    print(f"  Actual total: {n_twin:,}")
    print(f"  Overall ratio: {n_twin / li2_max:.4f}")
    print(f"  Max angular deviation: {np.abs(deviation).max():.4f} rad "
          f"({np.degrees(np.abs(deviation).max()):.2f} deg)")
    print(f"  RMS angular deviation: {np.sqrt(np.mean(deviation**2)):.4f} rad")

    # Uniformity test on the circle
    # KS test: compare theta_hl / (2*pi) with uniform [0,1]
    u = np.sort(li2_vals / li2_max)
    ecdf = np.arange(1, n_twin + 1) / n_twin
    ks = np.max(np.abs(ecdf - u))
    ks_crit = 1.36 / np.sqrt(n_twin)
    print(f"  KS statistic: {ks:.6f} (critical at 5%: {ks_crit:.6f})")
    if ks < ks_crit:
        print(f"  --> H-L prediction passes KS test")
    else:
        print(f"  --> H-L prediction FAILS KS test (systematic deviation)")

    # ================================================================
    # PART 3: Quick gap autocorrelation (confirming Task 14 result)
    # ================================================================
    print("\n--- Gap Autocorrelation ---")
    gaps = np.diff(twins).astype(np.float64)
    mean_gap = gaps.mean()
    centered = gaps - mean_gap

    # Autocorrelation via FFT
    n = len(centered)
    F = np.fft.rfft(centered, n=2*n)  # zero-pad for linear correlation
    acf = np.fft.irfft(F * np.conj(F))[:n]
    acf /= acf[0]  # normalize

    print(f"  Lag 1 autocorrelation: {acf[1]:+.4f}")
    print(f"  Lag 2 autocorrelation: {acf[2]:+.4f}")
    print(f"  Lag 3 autocorrelation: {acf[3]:+.4f}")
    print(f"  Expected noise level:  +/-{2/np.sqrt(n):.4f}")

    # ================================================================
    # Plots
    # ================================================================
    print("\nPlotting ...")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) |S(alpha)|^2 for twin primes
    ax = axes[0, 0]
    ax.plot(alphas_uniform, power_twin / n_sub, "b-", lw=0.3, alpha=0.7)
    # Mark major arcs
    for q in range(1, 7):
        for a in range(q):
            target = a / q
            ax.axvline(target, color="red", lw=0.3, alpha=0.3)
    ax.set_xlabel("alpha")
    ax.set_ylabel("|S(alpha)|^2 / n")
    ax.set_title("Circle method: twin prime exponential sum")
    ax.set_xlim(0, 0.5)  # symmetric, show half

    # (b) Zoom on major arcs: near alpha=0 and alpha=1/2
    ax = axes[0, 1]
    mask_zoom = alphas_uniform < 0.05
    ax.plot(alphas_uniform[mask_zoom], power_twin[mask_zoom] / n_sub,
            "b-", lw=1, label="Twins")
    ax.plot(alphas_uniform[mask_zoom], power_all[mask_zoom] / n_all_sub,
            "r-", lw=1, alpha=0.5, label="All primes")
    ax.set_xlabel("alpha (near 0)")
    ax.set_ylabel("|S(alpha)|^2 / n")
    ax.set_title("Major arc near alpha = 0")
    ax.legend(fontsize=8)

    # (c) Stereographic circle: twin primes on the unit circle
    ax = axes[1, 0]
    # Plot a subsample on the circle
    n_circ = min(5000, n_twin)
    idx = np.linspace(0, n_twin - 1, n_circ, dtype=int)
    x = np.cos(theta_hl[idx])
    y = np.sin(theta_hl[idx])
    ax.scatter(x, y, s=0.5, alpha=0.3, c="steelblue")
    ax.set_xlim(-1.3, 1.3)
    ax.set_ylim(-1.3, 1.3)
    ax.set_aspect("equal")
    ax.set_title("Twin primes on H-L rescaled circle")
    # Draw unit circle
    t = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.cos(t), np.sin(t), "k-", lw=0.5, alpha=0.3)

    # (d) H-L deviation vs prime index
    ax = axes[1, 1]
    step = max(1, n_twin // 5000)
    ax.plot(twins[::step].astype(float), deviation[::step], "b.", ms=0.3,
            alpha=0.3)
    ax.axhline(0, color="red", ls="--", lw=0.5)
    ax.set_xlabel("Twin prime p")
    ax.set_ylabel("Angular deviation from H-L prediction (rad)")
    ax.set_title(f"H-L micro-accuracy (KS={ks:.5f})")
    ax.set_xscale("log")

    fig.tight_layout()
    fig.savefig(OUTPUT / "circle_method.png", dpi=150)
    print(f"  saved output/circle_method.png")

    plt.close("all")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
