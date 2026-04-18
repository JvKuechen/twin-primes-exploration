# Twin Primes on the Friedlander-Iwaniec Curve

Computational exploration of the twin prime conjecture through algebraic number theory, sieve methods, and multiple number rings.

## What this is

A computational investigation of twin primes restricted to the Friedlander-Iwaniec polynomial surface (primes of the form $a^2 + b^4$). The question: can the algebraic structure of this surface bypass the parity barrier that blocks known approaches to the twin prime conjecture.

29 Python scripts, 7 proof documents, a Lean 4 formalisation, and a writeup.

## Key Findings

Computational results (reproducible):

- F-I twin prime growth rate: $\alpha = 0.77$ (predicted $0.75$) at $N = 10^{10}$.
- Hardy-Littlewood accuracy: $0.9982 \pm 0.0006$ across all 123 even gaps from 2 to 246.
- Singular series accounts for congruence-class variation: Pearson $r = 0.996$.
- F-I Kloosterman constant: $1.84$ (Weil bound: $2.0$).
- Shifted convolution twin constant: $1.546$ (converged by $N = 10^5$).
- 68/32 asymmetry favouring $p+2$ twins, explained by the mod-5 obstruction.

Proof attempts:

- Result A (bounded gaps near F-I values): appears valid via Maynard-Tao with $M_3 = 8.07 > 8$. Corrected statement: primes near F-I values, not necessarily F-I primes.
- Result B (twin primes via two-layer architecture): not established. BV $> 1/2$ at smooth moduli gives bounded gaps but not a specific gap.

The parity barrier: hit from eight directions (standard sieves, F-I sieve, Polymath two-layer, Maynard-Tao, Hecke characters, shifted convolutions, representation counts, $n^2-1$ factorisation). All reduce to the same obstruction -- distinguishing prime from semiprime using multiplicative information only.

## Quick Start

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

# Run a single analysis
python scripts/angular_distribution.py

# Run everything (~20 min)
python scripts/run_all.py
```

System packages needed before `pip install` on a fresh machine:
`python3-venv`, `python3-dev`, `libgmp-dev`, `libmpfr-dev`, `libmpc-dev`.

## Repository Structure

```
scripts/              29 Python scripts (all analyses)
  run_all.py          Runs everything in dependency order
  angular_distribution.py    Gaussian prime angles
  fi_growth.py               F-I growth rate
  fi_deep_dive.py            Locally-enriched congruence classes
  fingerprint.py             H-L across all gaps
  dual_ring_torus.py         Dual-ring independence
  simultaneous_norm.py       Z[sqrt(-2)] constraint surface
  hecke_separation_test.py   Adversarial control: rules out Hecke approach
  shifted_convolution.py     S(N) decomposition
  convolution_wall.py        Where parity blocks this approach
  ...                        (see scripts/ for full list)

proof/                8 formal proof documents
  01_bv_for_fi_primes.md       BV at theta=1/2 (cites FI98)
  02_result_a_bounded_gaps.md  Bounded gaps near F-I values
  03_compatibility_lemma.md    CRT decoupling (with corrections)
  04_result_b_twin_primes.md   Twin primes (status: not established)
  05_parameter_matching.md     FI98 + Polymath 8a (with corrections)
  06_siegel_walfisz_verification.md  S-W for F-I sequence
  07_adversarial_review.md     Flaw analysis
  08_research_directions.md    Inverse-isomorphism and non-sieve angles

lean_proof/           Lean 4 formalization
  TwinPrimeProof/Basic.lean   Conditional proof (axiom-dependent)

output/               Generated plots (tracked) and data (gitignored)
writeup.md            Master document with all findings
proof_sketch.md       Proof architecture and lemma classifications
handoff.md            Session context and status
```

## Eight approaches, one obstruction

Every approach to twin primes tested here hits the parity barrier:

| # | Approach | Form of the obstruction |
|---|----------|-------------------------|
| 1 | Standard sieves | Cannot distinguish prime from almost-prime |
| 2 | F-I sieve | Breaks parity for one prime only |
| 3 | F-I + Polymath 8a | Smooth moduli give bounded gaps, not a specific gap |
| 4 | Maynard-Tao ($k=2$) | $M_2 = 4.98 < 8.0$ threshold |
| 5 | Hecke characters | Proximity effect, not twin-specific |
| 6 | Shifted convolution | Mobius sign oscillates at $\sqrt{N}$ |
| 7 | Representation count | Cannot separate primes from prime squares |
| 8 | $n^2 - 1$ factorisation | $\Omega$ splits additively across coprime factors |

See `proof/07_adversarial_review.md` for details.

## Dependencies

- Python 3.10+
- gmpy2, sympy, numpy, matplotlib (see requirements.txt)
- Optional: Lean 4 / elan (for the formalization)

## License

MIT
