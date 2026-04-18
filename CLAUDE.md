# Twin Primes Research

Computational exploration of the twin prime conjecture through algebraic number theory, sieve methods, and the Friedlander-Iwaniec curve.

## Environment

WSL2 (Ubuntu). Prior Windows/PowerShell setup is no longer used.

## Setup

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

If `python3 -m venv` fails on a fresh system, install `python3-venv`, `python3-dev`, `libgmp-dev`, `libmpfr-dev`, `libmpc-dev` (the last three are required to build `gmpy2` from source if no wheel is available).

## Stack

- Python 3.12+
- **gmpy2** -- arbitrary-precision arithmetic and primality testing
- **sympy** -- symbolic math, number theory functions
- **numpy** -- array computation
- **matplotlib** -- plotting

## Running Scripts

All scripts in `scripts/`. Run from project root with the venv active:

```bash
.venv/bin/python scripts/<script>.py
```

Or, after `source .venv/bin/activate`:

```bash
python scripts/<script>.py
```

Output plots go to `output/`. `.npz` data files are gitignored and regenerable.

## Directories

- `scripts/` -- All computation and analysis scripts (29 scripts)
- `output/` -- Generated plots (.png) and data files (.npz)
- `proof/` -- Formal proof documents and adversarial review
- `lean_proof/` -- Lean 4 formalization (conditional, axiom-dependent)
- `writeup.md` -- Master document: all findings and analysis
- `proof_sketch.md` -- Proof architecture with lemma classifications
- `handoff.md` -- Session context and status tracking

## Key Results

See `writeup.md` for the full picture. Summary:

- F-I twin prime growth rate verified (alpha=0.77, near predicted 0.75)
- Hardy-Littlewood accuracy: 0.9982 +/- 0.0006 across 123 gaps
- Singular series explains all congruence-class variation (r=0.996)
- Kloosterman bounds for F-I curve: 1.84 < 2.0 (Weil bound)
- Parity barrier hit from 8 independent directions (documented in proof/07)
- Result A (bounded gaps near F-I values): likely valid, pending BV verification
- Result B (twin primes): fatal flaw found in adversarial review
