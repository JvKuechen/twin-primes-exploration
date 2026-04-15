"""
Task 14: Fourier modes of twin-producing (a,b) lattice.

We have ~200K (a,b) pairs where a^2 + b^4 is a twin prime.
Compute the 2D Fourier transform of this point set and look
for modes with anomalously large amplitude.

If a mode (k1, k2) is large, it means twin-producing pairs
have a periodic tendency: a = k1 (mod period), b = k2 (mod period).
This would point at exploitable structure -- and at a specific
modular form or character sum that encodes it.

Method:
  1. Build a 2D indicator grid: grid[a][b] = 1 if (a,b) produces a twin
  2. Compute 2D FFT
  3. Normalize by the FFT of ALL F-I primes (to remove trivial density effects)
  4. Look for anomalous peaks

Output:
  output/fourier_ab.png        -- power spectrum + peak analysis
  output/fourier_ab_data.npz   -- Fourier coefficients
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
from time import perf_counter

OUTPUT = Path("output")


def main():
    OUTPUT.mkdir(exist_ok=True)
    t0 = perf_counter()

    # Load data
    print("Loading F-I data ...")
    data = np.load(OUTPUT / "fi_deep_data.npz")
    primes = data["primes"]
    a_vals = data["a_vals"]
    b_vals = data["b_vals"]
    is_twin = data["is_twin"]

    n_fi = len(primes)
    n_twin = int(is_twin.sum())
    a_max = int(a_vals.max())
    b_max = int(b_vals.max())
    print(f"  {n_fi:,} F-I primes, {n_twin:,} twins")
    print(f"  a range: 1..{a_max}, b range: 1..{b_max}")

    # ================================================================
    # Approach 1: Fourier analysis via exponential sums at small periods
    # For each period pair (P_a, P_b), compute the Fourier coefficient:
    #   F(k_a, k_b) = sum over twin (a,b) of e(k_a*a/P_a + k_b*b/P_b)
    # Normalized by the same sum over ALL F-I primes.
    # A ratio significantly != 1 means twins are non-uniform at that frequency.
    # ================================================================

    print("\n--- Approach 1: Small-period Fourier scan ---")

    # Test periods 2 through 30 (captures mod structure)
    periods = list(range(2, 31))
    max_ratio = 0
    top_hits = []

    a_twin = a_vals[is_twin]
    b_twin = b_vals[is_twin]

    for P in periods:
        # For each frequency pair (ka, kb) with 0 <= ka < P, 0 <= kb < P
        # Compute F_twin(ka, kb) and F_all(ka, kb)
        # The ratio |F_twin| / |F_all| * (n_fi / n_twin) should be ~1

        phase_a_twin = 2 * np.pi * (a_twin % P).astype(np.float64) / P
        phase_b_twin = 2 * np.pi * (b_twin % P).astype(np.float64) / P
        phase_a_all = 2 * np.pi * (a_vals % P).astype(np.float64) / P
        phase_b_all = 2 * np.pi * (b_vals % P).astype(np.float64) / P

        for ka in range(P):
            for kb in range(P):
                if ka == 0 and kb == 0:
                    continue  # DC component, skip

                # Twin Fourier coefficient
                angles_t = ka * phase_a_twin + kb * phase_b_twin
                Ft = np.abs(np.sum(np.exp(1j * angles_t)))

                # All F-I primes Fourier coefficient
                angles_a = ka * phase_a_all + kb * phase_b_all
                Fa = np.abs(np.sum(np.exp(1j * angles_a)))

                # Normalize: if twins are a random subset, expect Ft/Fa ~ n_twin/n_fi
                expected_Ft = Fa * n_twin / n_fi
                if expected_Ft > 100:  # enough signal to be meaningful
                    ratio = Ft / expected_Ft
                    if ratio > max_ratio:
                        max_ratio = ratio
                    if ratio > 1.5 or (P <= 6 and ratio > 1.1):
                        top_hits.append((P, ka, kb, Ft, expected_Ft, ratio))

        if P <= 10 or P % 5 == 0:
            print(f"  Period {P}: scanned {P*P-1} modes")

    top_hits.sort(key=lambda x: -x[5])
    print(f"\n  Max ratio across all modes: {max_ratio:.4f}")
    print(f"  Modes with ratio > 1.5: {sum(1 for h in top_hits if h[5] > 1.5)}")
    print(f"  Modes with ratio > 1.1: {len(top_hits)}")

    if top_hits:
        print(f"\n  Top 15 Fourier modes (twin enrichment):")
        print(f"  {'P':>4} {'ka':>4} {'kb':>4} {'|Ft|':>10} {'expected':>10} {'ratio':>7}")
        for P, ka, kb, Ft, exp, ratio in top_hits[:15]:
            print(f"  {P:>4} {ka:>4} {kb:>4} {Ft:>10.1f} {exp:>10.1f} {ratio:>7.4f}")

    # ================================================================
    # Approach 2: 2D FFT on a binned grid
    # Bin (a mod M, b mod M) for a moderate M, compute 2D FFT
    # of the twin fraction per bin
    # ================================================================

    print("\n--- Approach 2: 2D FFT of twin fraction grid ---")

    for M in [30, 60, 120]:
        # Build grids
        a_mod = a_vals % M
        b_mod = b_vals % M
        at_mod = a_twin % M
        bt_mod = b_twin % M

        all_grid = np.zeros((M, M), dtype=np.float64)
        twin_grid = np.zeros((M, M), dtype=np.float64)

        for i in range(n_fi):
            all_grid[a_mod[i], b_mod[i]] += 1
        for i in range(n_twin):
            twin_grid[at_mod[i], bt_mod[i]] += 1

        # Twin fraction grid (avoid division by zero)
        frac_grid = np.where(all_grid > 50,
                             twin_grid / all_grid,
                             n_twin / n_fi)

        # Remove DC (mean)
        frac_centered = frac_grid - frac_grid.mean()

        # 2D FFT
        F = np.fft.fft2(frac_centered)
        power = np.abs(F) ** 2
        # Normalize: power of white noise would be ~ var(frac) * M^2
        noise_power = np.var(frac_centered) * M * M
        power_norm = power / max(noise_power, 1e-10)

        # Find peaks (excluding DC)
        power_norm[0, 0] = 0
        max_pn = power_norm.max()
        peak_idx = np.unravel_index(np.argmax(power_norm), power_norm.shape)

        print(f"\n  Grid M={M}:")
        print(f"    Twin fraction range: [{frac_grid[all_grid>50].min():.4f}, "
              f"{frac_grid[all_grid>50].max():.4f}]")
        print(f"    Mean: {frac_grid.mean():.4f}, Std: {frac_centered.std():.4f}")
        print(f"    Max normalized power: {max_pn:.2f} at mode {peak_idx}")
        print(f"    (Random expectation: ~1.0)")

        # Top 5 modes
        flat_idx = np.argsort(power_norm.ravel())[::-1]
        print(f"    Top 5 modes:")
        for rank in range(5):
            idx = np.unravel_index(flat_idx[rank], (M, M))
            pwr = power_norm[idx]
            print(f"      mode ({idx[0]:>3}, {idx[1]:>3}): "
                  f"normalized power = {pwr:.2f}")

    # ================================================================
    # Approach 3: Power spectrum of twin spacing
    # Quick preview (full version in Task 16)
    # ================================================================

    print("\n--- Approach 3: Twin gap power spectrum (preview) ---")

    twin_primes_sorted = np.sort(primes[is_twin])
    gaps = np.diff(twin_primes_sorted)
    n_gaps = len(gaps)

    # Detrend: subtract running mean
    win = min(1000, n_gaps // 10)
    if win > 1:
        running_mean = np.convolve(gaps.astype(float),
                                   np.ones(win) / win, mode="valid")
        detrended = gaps[win//2:win//2+len(running_mean)] - running_mean

        # FFT
        F_gaps = np.fft.rfft(detrended)
        power_gaps = np.abs(F_gaps) ** 2
        freqs = np.fft.rfftfreq(len(detrended))

        # Normalize by mean power
        mean_power = power_gaps[1:].mean()
        peak_power = power_gaps[1:].max()
        peak_freq = freqs[1 + np.argmax(power_gaps[1:])]

        print(f"  {n_gaps:,} gaps analyzed")
        print(f"  Mean gap: {gaps.mean():.1f}")
        print(f"  Peak normalized power: {peak_power/mean_power:.2f}")
        print(f"  Peak frequency: {peak_freq:.6f} (period ~ {1/peak_freq:.0f} gaps)")
        print(f"  (Random expectation for peak: ~{np.log(n_gaps):.1f})")

    # ================================================================
    # Plots
    # ================================================================
    print("\nPlotting ...")

    fig, axes = plt.subplots(2, 2, figsize=(14, 10))

    # (a) 2D power spectrum for M=30
    ax = axes[0, 0]
    M = 30
    a_mod = a_vals % M
    b_mod = b_vals % M
    all_grid = np.zeros((M, M))
    twin_grid = np.zeros((M, M))
    for i in range(n_fi):
        all_grid[a_mod[i], b_mod[i]] += 1
    at_mod = a_twin % M
    bt_mod = b_twin % M
    for i in range(n_twin):
        twin_grid[at_mod[i], bt_mod[i]] += 1
    frac = np.where(all_grid > 50, twin_grid / all_grid, n_twin / n_fi)
    F30 = np.fft.fft2(frac - frac.mean())
    pwr30 = np.abs(np.fft.fftshift(F30)) ** 2
    pwr30 /= max(pwr30.max(), 1e-10)
    im = ax.imshow(pwr30, cmap="hot", aspect="equal",
                   extent=[-M//2, M//2, -M//2, M//2])
    ax.set_xlabel("Frequency k_a")
    ax.set_ylabel("Frequency k_b")
    ax.set_title("2D Power spectrum (mod 30 grid)")
    plt.colorbar(im, ax=ax, label="Normalized power")

    # (b) Twin fraction heatmap (mod 30)
    ax = axes[0, 1]
    im2 = ax.imshow(frac.T, cmap="RdYlGn", aspect="equal",
                    origin="lower", interpolation="nearest")
    ax.set_xlabel("a mod 30")
    ax.set_ylabel("b mod 30")
    ax.set_title(f"Twin fraction by (a,b) mod 30")
    plt.colorbar(im2, ax=ax, label="Twin rate")

    # (c) Power spectrum of gap sequence
    ax = axes[1, 0]
    if win > 1:
        ax.plot(freqs[1:len(freqs)//4],
                power_gaps[1:len(freqs)//4] / mean_power,
                "b-", lw=0.5, alpha=0.7)
        ax.axhline(1.0, color="red", ls="--", lw=1, label="Mean level")
        ax.axhline(np.log(n_gaps), color="orange", ls="--", lw=1,
                   label=f"Expected peak ({np.log(n_gaps):.1f})")
        ax.set_xlabel("Frequency (cycles per gap)")
        ax.set_ylabel("Normalized power")
        ax.set_title("Power spectrum of F-I twin gap sequence")
        ax.legend(fontsize=8)

    # (d) Fourier scan summary: ratio histogram
    ax = axes[1, 1]
    if top_hits:
        ratios = [h[5] for h in top_hits]
        all_ratios = []
        # Collect all ratios for histogram
        for P in range(2, 16):
            phase_a_twin = 2 * np.pi * (a_twin % P).astype(np.float64) / P
            phase_b_twin = 2 * np.pi * (b_twin % P).astype(np.float64) / P
            phase_a_all = 2 * np.pi * (a_vals % P).astype(np.float64) / P
            phase_b_all = 2 * np.pi * (b_vals % P).astype(np.float64) / P
            for ka in range(P):
                for kb in range(P):
                    if ka == 0 and kb == 0:
                        continue
                    Ft = np.abs(np.sum(np.exp(1j * (ka*phase_a_twin + kb*phase_b_twin))))
                    Fa = np.abs(np.sum(np.exp(1j * (ka*phase_a_all + kb*phase_b_all))))
                    exp_Ft = Fa * n_twin / n_fi
                    if exp_Ft > 100:
                        all_ratios.append(Ft / exp_Ft)
        ax.hist(all_ratios, bins=50, density=True, alpha=0.7, color="steelblue",
                edgecolor="none")
        ax.axvline(1.0, color="red", ls="--", lw=1.5, label="Expected (1.0)")
        ax.set_xlabel("Fourier ratio (twin / expected)")
        ax.set_ylabel("Density")
        ax.set_title(f"Distribution of Fourier ratios (periods 2-15)")
        ax.legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUTPUT / "fourier_ab.png", dpi=150)
    print(f"  saved output/fourier_ab.png")

    plt.close("all")
    print(f"\nTotal: {perf_counter()-t0:.1f}s")


if __name__ == "__main__":
    main()
