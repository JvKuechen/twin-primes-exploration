"""
Run all analyses in dependency order.

Usage: python scripts/run_all.py
Requires: pip install -r requirements.txt

Total runtime: ~15-20 minutes (most scripts take 1-30 seconds,
smooth_bv.py takes ~20 minutes).

Output: plots in output/*.png, data in output/*.npz
"""

import subprocess
import sys
import time
from pathlib import Path

SCRIPTS = [
    # Phase 1: Core computations (no dependencies)
    "angular_distribution.py",      # Gaussian prime angles (2s)
    "fi_growth.py",                 # F-I growth rate (9s)
    "fingerprint.py",               # H-L across all gaps (11s)
    "binary_exploration.py",        # Binary structure (3s)

    # Phase 1b: Depends on fi_growth output
    "fi_deep_dive.py",             # Congruence sweet spots (17s)

    # Phase 1c: Depends on fi_deep_dive output
    "fi_singular_series.py",       # Singular series verification (27s)
    "level_of_distribution.py",    # Empirical BV (43s)
    "sweetspot_lod.py",            # Sweet-spot restriction (63s)

    # Phase 1d: Other explorations
    "dual_ring_torus.py",          # Dual-ring torus (2s)
    "circle_method.py",            # Circle method + stereographic (16s)
    "fourier_ab_lattice.py",       # Fourier modes of (a,b) lattice (562s)

    # Phase 2: Proof framework
    "type1_and_kloosterman.py",    # Type I + Kloosterman (3s)
    "proof_framework.py",          # Proof architecture (0.1s)
    "sieve_proof_v2.py",           # Main/error evaluation (0.3s)
    "epsilon_estimate.py",         # F-I epsilon advantage (0.1s)
    "maynard_tao_optimization.py", # M_k constants (0.3s)
    "siegel_walfisz_verify.py",    # S-W verification (0.7s)
    "smooth_bv.py",                # Smooth BV (1224s -- the long one)

    # Phase 3: Z[sqrt(-2)] exploration
    "simultaneous_norm.py",        # Constraint surface (3s)
    "shift_algebra.py",            # Algebraic structure (0.2s)
    "angular_structure_deep.py",   # Angular deep dive (0.2s)
    "hecke_connection.py",         # Hecke L-function (3s)
    "hecke_separation_test.py",    # Adversarial: proximity effect (21s)

    # Phase 4: Shifted convolution
    "shifted_convolution.py",      # S(N) decomposition (0.6s)
    "convolution_wall.py",         # Parity wall (4s)
    "representation_count.py",     # r(n) as detector (36s)
    "n_squared_minus_1.py",        # Omega spectrum (21s)
    "joint_representation.py",     # Multi-ring detection (0.3s)
]

# These have known issues (Unicode, overflow) but results are captured
SKIP = ["sieve_proof.py"]


def main():
    root = Path(__file__).parent.parent
    scripts_dir = root / "scripts"
    output_dir = root / "output"
    output_dir.mkdir(exist_ok=True)

    failed = []
    total_time = 0

    for script in SCRIPTS:
        path = scripts_dir / script
        if not path.exists():
            print(f"SKIP (not found): {script}")
            continue

        print(f"\n{'='*60}")
        print(f"RUNNING: {script}")
        print(f"{'='*60}")

        t0 = time.perf_counter()
        result = subprocess.run(
            [sys.executable, str(path)],
            cwd=str(root),
            capture_output=False,
            timeout=1800  # 30 min max per script
        )
        elapsed = time.perf_counter() - t0
        total_time += elapsed

        if result.returncode != 0:
            print(f"FAILED: {script} (exit code {result.returncode})")
            failed.append(script)
        else:
            print(f"OK: {script} ({elapsed:.1f}s)")

    print(f"\n{'='*60}")
    print(f"COMPLETE: {len(SCRIPTS) - len(failed)}/{len(SCRIPTS)} scripts succeeded")
    if failed:
        print(f"FAILED: {', '.join(failed)}")
    print(f"Total time: {total_time:.0f}s ({total_time/60:.1f} min)")
    print(f"Output in: {output_dir}")


if __name__ == "__main__":
    main()
