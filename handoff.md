# Twin Primes Research -- Handoff

Last updated: 2026-04-17.

## Project summary

Computational investigation of the twin prime conjecture through algebraic number theory. Four phases of work; 29 scripts; output data in `output/` (plots tracked, `.npz` gitignored).

## What was explored

Four priority research directions:

1. Angular distribution of twin-producing Gaussian primes.
2. Growth rate on the Friedlander-Iwaniec curve ($a^2 + b^4$).
3. Algebraic fingerprint across all even gaps from 2 to 246.
4. Dual-ring stereoscopic view in $\mathbb{Z}[i] \times \mathbb{Z}[\sqrt{-2}]$.

Subsequent explorations: Fourier analysis, circle method, stereographic rescaling, simultaneous norm sieve, Hecke characters, shifted convolutions, multi-ring detection.

## What survived review

- Result A (bounded gaps near F-I values). Maynard-Tao with $k=3$, $M_3 = 8.07 > 8$. Statement was weakened after adversarial review: primes near F-I values, not necessarily F-I primes.
- Computational dataset. Growth rate $\alpha = 0.77$; singular series Pearson $r = 0.996$; Hardy-Littlewood universality $0.9982 \pm 0.0006$ across 123 gaps; Kloosterman constant $C_{\mathcal{F}} = 1.84$; shifted convolution constant $1.546$.
- Parity barrier: hit from eight directions, all reducing to the same obstruction.

## What was ruled out

- Result B (twin primes via two-layer F-I + Polymath). BV $> 1/2$ at smooth moduli gives bounded gaps, not a specific gap. Requires Elliott-Halberstam.
- Hecke angular structure. Proximity effect, not twin-specific: an adversarial control test showed $k = 2$ correlation matching $k = 4, 6, 8, 10, 50$.

## The parity barrier, eight forms

1. Standard sieves: cannot distinguish prime from almost-prime.
2. F-I sieve: breaks parity for one prime only.
3. F-I + Polymath two-layer: smooth moduli only.
4. Maynard-Tao $k=2$: $M_2 = 4.98 < 8$.
5. Hecke angular: proximity effect.
6. Shifted convolution: Mobius sign oscillation.
7. Representation count: primes vs. prime squares.
8. $n^2 - 1$ factorisation: $\Omega$ splits additively.

All reduce to: distinguishing prime from semiprime using multiplicative information (Bombieri 1976).

## Key documents

- `writeup.md`: full findings with numerical values.
- `proof_sketch.md`: proof architecture with lemma classifications.
- `proof/07_adversarial_review.md`: flaw list.
- `proof/02_result_a_bounded_gaps.md`: Result A, corrected statement.
- `proof/04_result_b_twin_primes.md`: Result B, with status caveat.

## Environment

WSL2 (Ubuntu 24.04). Python 3.12.3 in `.venv/`. See `CLAUDE.md` for setup.

## Recent additions (2026-04-17)

- Environment migrated from Windows/PowerShell to WSL2 (Ubuntu 24.04).
- `.claude/rules/windows-shell.md` renamed to `shell-style.md` and rewritten for POSIX shell.
- Setup instructions in `CLAUDE.md` and `README.md` updated for WSL.
- Prose in proof documents edited for a neutral mathematical register.
- `proof/08_research_directions.md` added: catalogue of inverse-isomorphism angles and non-sieve candidates, with viability verdicts.
- `scripts/proximity_decay.py` added: extended Hecke angular sweep $k = 2, \ldots, 500$. $k = 2$ residual $z = +0.17$ on a fitted $1/\sqrt{k}$ decay; the earlier adversarial ruling holds.

## Resume instructions

Read `writeup.md` for the complete picture. Scripts in `scripts/`; data in `output/`; Lean formalisation in `lean_proof/` (type-checks, axiom-dependent).
