# Twin Primes Research -- Handoff

**Date**: 2026-04-15

## Project Summary

Computational exploration of the twin prime conjecture through algebraic number theory. Four phases of work, 50+ tasks, 29 scripts.

## What Was Explored

Four priority research directions:
1. Angular distribution of twin-producing Gaussian primes
2. Growth rate on the Friedlander-Iwaniec curve (a^2 + b^4)
3. Algebraic fingerprint difficulty vs gap size (all gaps 2-246)
4. Dual-ring stereoscopic view (Z[i] x Z[sqrt(-2)])

Plus subsequent explorations: Fourier analysis, circle method, stereographic rescaling, simultaneous norm sieve, Hecke characters, shifted convolutions, multi-ring detection.

## What Survived Review

- **Result A** (bounded gaps near F-I values): Maynard-Tao with k=3, M_3=8.07 > 8. Statement weakened after adversarial review (primes NEAR F-I values, not F-I primes specifically).
- **Computational dataset**: Growth rate (alpha=0.77), singular series (r=0.996), H-L universality (0.9982 +/- 0.0006 across 123 gaps), Kloosterman constant (1.84), shifted convolution constant (1.546).
- **Wall analysis**: Parity barrier hit from 8 directions, all the same wall.

## What Was Killed

- **Result B** (twin primes via F-I + Polymath two-layer): Fatal flaw -- BV > 1/2 at smooth moduli gives bounded gaps, not twins. Needs Elliott-Halberstam.
- **Hecke angular structure**: Proximity effect, not twin-specific. Killed by adversarial control test (k=2 correlation same as k=4,6,8,10,50).

## The Wall (8 Costumes)

1. Standard sieves: can't tell prime from almost-prime
2. F-I sieve: breaks parity for ONE prime only
3. F-I + Polymath two-layer: smooth moduli only
4. Maynard-Tao k=2: M_2=4.98 < 8 threshold
5. Hecke angular: proximity effect
6. Shifted convolution: Mobius sign oscillation
7. Representation count: primes vs prime-squares
8. n^2-1 factorization: Omega splits additively

All reduce to: distinguishing prime from semiprime using multiplicative information (Bombieri 1976).

## Key Documents

- `writeup.md` -- Complete findings with all numbers
- `proof_sketch.md` -- Proof architecture, lemma classifications
- `proof/07_adversarial_review.md` -- Full flaw list
- `proof/02_result_a_bounded_gaps.md` -- Result A (corrected statement)
- `proof/04_result_b_twin_primes.md` -- Result B (marked FLAWED)

## Resume Instructions

Read `writeup.md` for the complete picture. All scripts in `scripts/`, data in `output/`. Lean formalization in `lean_proof/` (type-checks but axiom-dependent).
