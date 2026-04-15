# Twin Primes on the Friedlander-Iwaniec Curve

Computational exploration of the twin prime conjecture through algebraic number theory, sieve methods, and multiple number rings.

## What This Is

A systematic computational investigation of twin primes restricted to the Friedlander-Iwaniec polynomial surface (primes of the form a^2 + b^4). The project explores whether the algebraic structure of this surface can bypass the parity barrier that blocks all known approaches to the twin prime conjecture.

29 scripts, 7 proof documents, a Lean 4 formalization, and a comprehensive writeup.

## Key Findings

**Computational results (solid, reproducible):**
- F-I twin prime growth rate: alpha = 0.77 (near predicted 0.75) at N = 10^10
- Hardy-Littlewood accuracy: 0.9982 +/- 0.0006 across all 123 even gaps from 2 to 246
- Singular series explains all congruence-class variation: Pearson r = 0.996
- F-I Kloosterman constant: 1.84 (below the Weil bound of 2.0)
- Shifted convolution twin constant: 1.546 (converged by N = 10^5)
- 68/32 asymmetry in F-I twins favoring p+2, fully explained by mod-5 obstruction

**Proof attempts (mixed):**
- Result A (bounded gaps near F-I values): likely valid via Maynard-Tao with M_3 = 8.07 > 8
- Result B (twin primes via two-layer architecture): fatal flaw found -- BV > 1/2 at smooth moduli gives bounded gaps but not twins

**The wall:** The parity barrier was hit from 8 independent directions (standard sieves, F-I sieve, Polymath two-layer, Maynard-Tao, Hecke characters, shifted convolutions, representation counts, n^2-1 factorization). All reduce to the same obstruction: distinguishing prime from semiprime using multiplicative information.

## Quick Start

```bash
python -m venv .venv
.venv/Scripts/activate          # Windows
# source .venv/bin/activate     # Linux/Mac
pip install -r requirements.txt

# Run a single analysis
python scripts/angular_distribution.py

# Run everything (~20 min)
python scripts/run_all.py
```

## Repository Structure

```
scripts/              29 Python scripts (all analyses)
  run_all.py          Runs everything in dependency order
  angular_distribution.py    Gaussian prime angles
  fi_growth.py               F-I growth rate
  fi_deep_dive.py            Congruence sweet spots
  fingerprint.py             H-L across all gaps
  dual_ring_torus.py         Dual-ring independence
  simultaneous_norm.py       Z[sqrt(-2)] constraint surface
  hecke_separation_test.py   Adversarial: killed Hecke approach
  shifted_convolution.py     S(N) decomposition
  convolution_wall.py        Where parity blocks this approach
  ...                        (see scripts/ for full list)

proof/                7 formal proof documents
  01_bv_for_fi_primes.md       BV at theta=1/2 (cites FI98)
  02_result_a_bounded_gaps.md  Bounded gaps near F-I values
  03_compatibility_lemma.md    CRT decoupling (with corrections)
  04_result_b_twin_primes.md   Twin primes (marked FLAWED)
  05_parameter_matching.md     FI98 + Polymath 8a (with corrections)
  06_siegel_walfisz_verification.md  S-W for F-I sequence
  07_adversarial_review.md     Full flaw analysis

lean_proof/           Lean 4 formalization
  TwinPrimeProof/Basic.lean   Conditional proof (axiom-dependent)

output/               Generated plots (tracked) and data (gitignored)
writeup.md            Master document with all findings
proof_sketch.md       Proof architecture and lemma classifications
handoff.md            Session context and status
```

## The 8 Walls

Every approach to twin primes eventually hits the parity barrier. This project documents hitting it from 8 directions:

| # | Approach | How the wall appears |
|---|----------|---------------------|
| 1 | Standard sieves | Can't distinguish prime from almost-prime |
| 2 | F-I sieve | Breaks parity for one prime, not both |
| 3 | F-I + Polymath 8a | Smooth moduli give bounded gaps, not twins |
| 4 | Maynard-Tao (k=2) | M_2 = 4.98 < 8.0 threshold |
| 5 | Hecke characters | Proximity effect, not twin-specific |
| 6 | Shifted convolution | Mobius sign oscillates at sqrt(N) |
| 7 | Representation count | Can't separate primes from prime-squares |
| 8 | n^2-1 factorization | Omega splits additively across coprime factors |

See `proof/07_adversarial_review.md` for details.

## Dependencies

- Python 3.10+
- gmpy2, sympy, numpy, matplotlib (see requirements.txt)
- Optional: Lean 4 / elan (for the formalization)

## License

MIT
