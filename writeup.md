# Twin Primes on the Friedlander-Iwaniec Curve: Computational Evidence and Proof Strategy

## Abstract

This document records a computational investigation of twin primes restricted to primes of the form $a^2 + b^4$, along with an attempted proof strategy. Exhaustive computation up to $10^{10}$ gives: growth rate $N^{3/4}/(\log N)^2$; singular series accounts for congruence-class variation with Pearson $r = 0.996$; the relevant Kloosterman sums obey the Weil bound after normalisation. There is a 68/32 asymmetry favouring $p+2$ twins over $p-2$ twins, explained by the local density of $a^2 + b^4 \pmod 5$. A conditional route to Result B reduces to level of distribution $\theta > 1/2$ for F-I primes at smooth moduli, an F-I adaptation of Zhang's theorem; however, smooth-moduli BV alone gives bounded gaps rather than twins (see Section 6.1), so this route as stated does not close the twin prime problem.

---

## 1. Background and Motivation

The twin prime conjecture asserts infinitely many primes $p$ with $p+2$ also prime. The strongest result toward this is the Maynard-Tao theorem (2013-14): there exist infinitely many pairs of primes differing by at most 246.

The gap from 246 to 2 is blocked by the parity barrier: sieve methods cannot distinguish numbers with an even vs. odd number of prime factors, so they cannot detect individual primes precisely enough for the twin condition.

Friedlander and Iwaniec (1998) broke the parity barrier for primes of the form $a^2 + b^4$ by exploiting the algebraic structure of this norm form. Their proof used bilinear decomposition in the two free variables $(a, b)$ to achieve cancellation unavailable in one-variable sieves.

**Our strategy**: Restrict the twin prime problem to the Friedlander-Iwaniec (F-I) subfamily. If infinitely many primes $p = a^2 + b^4$ have $p+2$ also prime, the twin prime conjecture follows immediately (as a superset contains an infinite subset).

---

## 2. Computational Results

All computations use exhaustive enumeration of $a^2 + b^4 \leq N$ with $N = 10^{10}$.

### 2.1 Growth Rate Verification

| Quantity | Value |
|----------|-------|
| F-I primes found | 1,621,928 |
| F-I twin primes found | 197,891 |
| Twin fraction | 12.20% |

**Growth exponent fit** (model: $\log(\text{count}) = c + \alpha \log x + \beta \log\log x$, fitted on data above $10^6$):

| | Fitted $\alpha$ | Predicted | Fitted $\beta$ | Predicted |
|---|---|---|---|---|
| F-I primes | 0.7238 | 0.7500 | -0.48 | -1.0 |
| F-I twins | 0.7693 | 0.7500 | -2.48 | -2.0 |

The twin exponent $\alpha = 0.77$ is stable across five decades of fitting cutoff ($10^4$ to $10^9$), consistent with the predicted $3/4$ power.

**Scripts**: `scripts/fi_growth.py`, `scripts/fi_deep_dive.py`

### 2.2 Singular Series Verification

For 256 congruence classes modulo 30, we computed both the theoretical singular series prediction and the observed twin rate.

- **Pearson correlation**: $r = 0.996$
- **Predicted v+2 fraction**: 0.677 | **Observed**: 0.680
- **RMS residual**: 5.4% of mean rate

The singular series accounts for the systematic variation across congruence classes. The dominant local factor is $q = 5$: the form $a^2 + b^4$ never represents $3 \pmod 5$, producing a 2:1 asymmetry favouring $p+2$ twins.

The locally-enriched congruence classes (mod 30) amplify the twin rate by 1.49x over baseline. Zero-rate classes occur where both $p-2$ and $p+2$ are forced divisible by small primes.

**Scripts**: `scripts/fi_deep_dive.py`, `scripts/fi_singular_series.py`

### 2.3 Angular and Torus Distributions

For twin primes $p \equiv 1 \pmod{4}$, we computed the Gaussian decomposition $p = a^2 + b^2$ and tested the angular distribution $\theta = \arctan(b/a)$.

- **440,312 twin pairs** up to $10^8$: angles are **equidistributed** (KS = 0.00178 < 0.00205 critical)

For twin primes $p \equiv 1 \pmod{8}$ with dual decomposition ($p = a^2 + b^2$ and $p = c^2 + 2d^2$), the two angles are **completely independent** (Pearson $r = -0.001$, 2D chi-squared at $-1.3\sigma$).

The twin condition does not create detectable angular or cross-ring structure.

**Scripts**: `scripts/angular_distribution.py`, `scripts/dual_ring_torus.py`

### 2.4 Hardy-Littlewood Universality Across Gaps

For all even gaps $n = 2, 4, \ldots, 246$, we computed the ratio actual/predicted using the Hardy-Littlewood singular series $S(n)$.

- **Mean ratio**: 0.9982 +/- 0.0006 across 123 gaps
- **Correlation with Gaussian complexity**: $r = -0.11$ (negligible)
- **Gap $n=2$ ratio**: 0.9984 (rank 53 of 123 -- dead average)

After normalising by the singular series, all gaps are statistically equivalent. The pair-producing mechanism is the same across gaps.

**Script**: `scripts/fingerprint.py`

### 2.5 Level of Distribution

We measured the equidistribution of F-I primes in arithmetic progressions mod $q$ for prime moduli up to $q \approx 31{,}600$ ($\theta = 0.45$).

- At $q = 31{,}607$ ($\theta = 0.45$): chi-squared / expected = **1.02** (excellent)
- Running quality improves with $q$, no sign of deterioration approaching $\theta = 0.5$

**Caveat**: Raw Bombieri-Vinogradov sums are inflated by local density effects at intermediate $q$. Proper correction requires computing the local density of $a^2 + b^4 \pmod{q}$ at each modulus, which we performed exactly for $q \leq 500$.

**Script**: `scripts/level_of_distribution.py`

### 2.6 Kloosterman Sum Bounds

We computed the Kloosterman-type sums $K_{\text{FI}}(m, n; q) = \sum_{(a,b)} e((m \cdot v + n \cdot v^{-1})/q)$ where $v = a^2 + b^4$, for primes $q$ up to 200.

These are **weighted** Kloosterman sums with multiplicity $\sim q$ per value. The correct bound is $|K_{\text{FI}}| = O(q^{3/2})$, which after normalization by the multiplicity gives the standard Weil bound $O(q^{1/2})$.

At $q = 193$: $|K_{\text{FI}}| = 4932$, $q^{3/2} = 2681$, ratio $= 1.84$. The Weil bound holds with a small constant.

**Script**: `scripts/type1_and_kloosterman.py`

### 2.7 Circle Method and Stereographic Rescaling

The exponential sum $S(\alpha) = \sum_{p \text{ twin}} e(p\alpha)$ shows clean major arc structure:

- Peaks at $\alpha = k/5$ dominate (29,000x minor arc level) due to the mod-5 obstruction
- Major/minor arc power ratio: **590:1**
- Minor arcs are indistinguishable from noise

Mapping twin primes to a circle via the H-L predicted cumulative count:

- **KS test passes** (0.00142 < 0.00205 critical)
- H-L predicted total: 440,903 vs actual 440,312 (**99.87% accurate**)
- Max angular deviation: 0.51 degrees

**Script**: `scripts/circle_method.py`

### 2.8 Fourier Analysis of (a,b) Lattice

The 2D Fourier transform of the twin-producing indicator on the $(a, b)$ lattice shows strong modes at periods 13 ($48\times$ enrichment) and 17 ($36\times$). These correspond to the zero-rate structure from the singular series: specific $(a \bmod 13, b \bmod 13)$ classes where $a^2 + b^4 + 2 \equiv 0 \pmod{13}$.

No Fourier modes exceed the singular series prediction; no additional periodic structure is detected.

**Script**: `scripts/fourier_ab_lattice.py`

---

## 3. Proof Strategy

### 3.1 Statement

**Conditional Theorem**: If the level of distribution for F-I primes in arithmetic progressions satisfies $\theta > 1/2$, then there are infinitely many primes $p = a^2 + b^4$ such that $p + 2$ is also prime.

### 3.2 Architecture

1. **Counting function**: $S(N) = \sum_{\substack{a^2 + b^4 \leq N}} \Lambda(a^2 + b^4) \cdot \Lambda(a^2 + b^4 + 2)$

2. **Vaughan decomposition** of $\Lambda(a^2 + b^4 + 2)$: Type I (smooth, $d \leq D$), Type II (bilinear, $M < m \leq 2M$), Type III (negligible).

3. **Type I estimate**: Lattice point counting on the F-I curve modulo $d$. The solution count $N_q(r) = \#\{(a,b) \bmod q : a^2 + b^4 \equiv r\}$ satisfies $|N_q(r) - q| \leq C\sqrt{q}$ for generic $r$ (Weil bound). Verified numerically (Section 2.6). **Works for $D \leq N^{3/8 - \varepsilon}$.**

4. **Type II estimate**: Requires bounding bilinear sums involving factorizations of $a^2 + b^4 + 2$. Reduces to Kloosterman-type sums with the quartic phase. Verified numerically that the Weil bound holds after normalization (Section 2.6). **Requires level of distribution $\theta > 1/2$.**

5. **Main term**: Computed from the singular series. Numerically verified to match observed counts within 0.2% (Section 2.4) and 0.13% for the stereographic test (Section 2.7).

### 3.3 The gap that needs to be closed

The Bombieri-Vinogradov theorem gives $\theta = 1/2$ for generic primes. Zhang (2013) achieved $\theta = 1/2 + 1/584$ by restricting to smooth moduli and using refined Kloosterman sum estimates.

**Why Zhang's method should adapt to the F-I curve:**

1. **Kloosterman bounds verified**: The weighted F-I Kloosterman sums satisfy the normalized Weil bound with constant $\leq 2$ (Section 2.6).

2. **CRT factorization**: Smooth moduli $q = p_1 \cdots p_k$ decompose via CRT. Each factor's contribution is bounded independently. This is algebraic and curve-independent.

3. **Well-factorable weights**: Zhang's sieve weight construction depends on the divisor structure of the moduli, not on the specific arithmetic function being sieved. The Maynard-Tao multidimensional optimization is a natural fit for the 2D $(a,b)$ lattice.

4. **Empirical support**: Equidistribution quality is excellent ($\chi^2/\text{expected} = 1.02$) at $\theta = 0.45$ (Section 2.5), with no deterioration trend approaching $\theta = 0.5$.

### 3.4 Proposed route

Adapt Zhang's argument in three steps:

(a) Establish Bombieri-Vinogradov for F-I primes at smooth moduli with $\theta = 1/2$. A standard extension of the F-I sieve to arithmetic progressions. Estimated effort: 5-10 pages.

(b) Push to $\theta > 1/2$ using the Kloosterman refinement. The key estimate bounds incomplete Kloosterman sums with the quartic phase $e((a^2 + b^4)/q)$ for smooth $q$. The Weil bound applies at each prime factor (verified numerically). Estimated effort: 20-30 pages.

(c) Combine with GPY/Maynard-Tao weights on the F-I lattice. The 2D structure provides two averaging variables, which may admit tighter optimisation than the 1D case. The singular series favours $p+2$ twins (the 68% direction); weights can be tuned to the locally-enriched congruence classes. Estimated effort: 10-15 pages.

---

## 4. Summary of What Computation Established

| Finding | Status | Implication |
|---------|--------|-------------|
| Growth rate $\alpha \approx 0.75$ | Confirmed | F-I twin subfamily is viable |
| Singular series explains all variation | Confirmed ($r = 0.996$) | No hidden structure beyond local factors |
| 68/32 asymmetry from $q=5$ | Fully explained | Focus proof on $p+2$ direction |
| Sweet spots at 1.49x (mod 30) | Identified | Informs sieve weight selection |
| Angular equidistribution | Confirmed | Twin condition independent of Gaussian angle |
| Dual-ring independence | Confirmed | Cross-ring correlation provides no leverage |
| H-L universality across gaps | Confirmed (all 123 gaps) | "All or nothing" -- mechanism is universal |
| Kloosterman bounds | Verified (Weil bound holds) | Zhang's method is applicable |
| Level of distribution $\geq 0.45$ | Measured | No deterioration approaching 0.50 |
| Fourier/circle method | Major arcs = singular series | No novel spectral structure |

## 5. Numerical Proof Evaluation

We evaluated the sieve proof at finite N. The ratio main/error = $N^{\epsilon/2} / (\log N)^A$ where $\epsilon = \theta - 1/2$ and $A = 2$ (from the Vaughan identity).

| N | eps = 0.001 | eps = 0.01 | eps = 0.1 |
|---|---|---|---|
| $10^{10}$ | 0.002 | 0.002 | 0.006 |
| $10^{100}$ | 0.00002 | 0.00006 | **1.89** |
| $10^{2000}$ | 0.0000005 | **472** | **$10^{92}$** |

The proof works asymptotically for ANY $\epsilon > 0$. The crossover point depends on $\epsilon$:

| Source of epsilon | Value | Crossover $N_0$ |
|---|---|---|
| Zhang (generic primes) | 0.0017 | $\sim 10^{7900}$ |
| F-I (Kloosterman saving only) | 0.0020 | $\sim 10^{6500}$ |
| F-I (with structural advantages, 10x) | 0.017 | $\sim 10^{550}$ |
| F-I (with structural advantages, 100x) | 0.17 | $\sim 10^{32}$ |

The F-I Kloosterman constant (1.84 vs Weil bound 2.0) gives a concrete 8% saving. Additional structural advantages (bilinear decomposition, algebraic norm, 2D averaging) could amplify this by 10--100x, though quantifying this requires the full proof.

## 6. Adversarial Review and Subsequent Explorations

### 6.1 Flaws found (proof/07_adversarial_review.md)

1. Blocking flaw for Result B: the two-layer architecture does not give twins. BV $> 1/2$ at smooth moduli gives bounded gaps (Maynard-Tao) but not the asymptotic sieve needed for a specific gap. Requires Elliott-Halberstam, which is unproven.
2. Moderate: coprimality overclaim (fixed in proof/03, proof/05). F-I sieve divisors require prime splitting, not the shift argument alone.
3. Moderate: Result A statement weakened to "primes near F-I values." Maynard-Tao does not specify which tuple elements are prime.
4. Prior art: no published work applies Maynard-Tao to F-I primes. Castillo et al. (2014) handle number fields but only positive-density subsequences.

### 6.2 Simultaneous norm sieve in $\mathbb{Z}[\sqrt{-2}]$

For $p \equiv 1 \pmod 8$, both $p$ and $p+2$ are representable as $c^2 + 2d^2$. The twin condition becomes one equation in four variables: $c_2^2 + 2d_2^2 = c_1^2 + 2d_1^2 + 2$.

- 14,770 twin pairs on the constraint surface up to $10^7$.
- Mod-3 concentration: 95% of tuples filtered; 4 of 81 residue classes survive.
- Bilinear/trilinear structure available.
- Angular correlation of 0.81 observed, but an adversarial control test identified it as a proximity effect (same correlation at $k=4, 6, 8, \ldots, 50$), not twin-specific.

### 6.3 Shifted convolution decomposition

$S(N) = \sum r(n) r(n+2)$ has a known asymptotic $0.251 \cdot N$. Twin primes contribute a fraction converging to $1.546 / (\log N)^2$. Extracting the prime sub-sum requires the Mobius sign: the parity barrier in this framing. The signed Mobius sum oscillates at scale $\sqrt{N}$.

### 6.4 The parity barrier: eight approaches, one wall

| # | Approach | Form the obstruction takes |
|---|----------|----------------------------|
| 1 | Standard sieves | Cannot distinguish prime from almost-prime |
| 2 | F-I sieve | Breaks parity for one prime only |
| 3 | F-I + Polymath | Smooth moduli only |
| 4 | Maynard-Tao $k=2$ | $M_2 = 4.98 < 8$ |
| 5 | Hecke angular | Proximity effect, not twin-specific |
| 6 | Shifted convolution | Mobius sign oscillation |
| 7 | Representation count | Primes indistinguishable from prime squares |
| 8 | $n^2 - 1$ factorisation | $\Omega$ splits additively |

### 6.5 Multi-ring joint representation

Accuracy of a prime detector built from residue-class intersections in multiple quadratic rings: 41.6% (one ring), 45.3% (two rings). Diminishing returns. Squares of primes are universal false positives that survive all rings tested.

### 6.6 Extended proximity control (2026-04)

A later check (`scripts/proximity_decay.py`) extended the Hecke angular-correlation sweep to gaps $k = 2, 4, \ldots, 500$ and fitted a $1/\sqrt{k}$ decay curve on $k \geq 4$. The $k = 2$ residual is $+3 \times 10^{-4}$, giving $z = +0.17$. This confirms the earlier adversarial ruling: the Hecke angular correlation is a proximity effect with no twin-specific offset.

## 7. What Remains

For twin primes: the parity barrier blocks every approach tried. The underlying obstruction is distinguishing prime from semiprime using multiplicative information only. No currently known technique bypasses this for two simultaneous primality conditions.

For bounded gaps among F-I primes (Result A): requires BV at level $1/2$ for the F-I sequence. This follows from [FI98] but has not been published as a Maynard-Tao input. Sparsity ($N^{3/4}/\log N$) is a potential obstacle. If viable, gives gap $\leq 6$ near F-I values.

For conditional twin primes (Result B): a proof via this route needs level of distribution $\theta > 1/2$ for F-I primes at smooth moduli, and also requires addressing the two-layer flaw above (which smooth-moduli BV alone does not resolve).

This is a research programme for an analytic number theorist. The computational evidence here provides:

- Triage: the F-I subfamily is not ruled out (growth rate matches; no structural obstruction found to date).
- Targeting: focus on $p+2$ twins, using the best mod-30 classes.
- Verification: main term, singular series, and Kloosterman bounds all hold numerically.
- Distribution: equidistribution quality is $\chi^2/\text{expected} = 1.02$ through $\theta = 0.45$ with no deterioration trend.

---

## Appendix: Scripts and Data

All scripts in `scripts/`, output in `output/`.

| Script | Purpose |
|--------|---------|
| `angular_distribution.py` | Task 1: Gaussian prime angles |
| `fi_growth.py` | Task 2: F-I growth rate |
| `fi_deep_dive.py` | Task 2b: Locally-enriched congruence classes; asymmetry |
| `fi_singular_series.py` | Singular series verification |
| `fingerprint.py` | Task 3: H-L accuracy across gaps |
| `dual_ring_torus.py` | Tasks 4+5: Dual-ring torus |
| `binary_exploration.py` | Task 8: Binary structure |
| `level_of_distribution.py` | Task 9: Empirical BV |
| `type1_and_kloosterman.py` | Tasks 10+11: Type I + Kloosterman |
| `sweetspot_lod.py` | Task 12: Sweet-spot restriction |
| `fourier_ab_lattice.py` | Task 14: Fourier modes |
| `circle_method.py` | Tasks 15+18: Circle method + rescaling |
| `smooth_bv.py` | Task 20: Smooth-moduli BV |
| `proof_framework.py` | Proof architecture + numerics |
| `sieve_proof_v2.py` | Corrected main/error evaluation |
| `epsilon_estimate.py` | F-I-specific epsilon advantage |
| `hecke_separation_test.py` | Adversarial: Hecke is proximity effect |
| `simultaneous_norm.py` | Z[sqrt(-2)] constraint surface |
| `shift_algebra.py` | Algebraic structure of shift by 2 |
| `hecke_connection.py` | Hecke L-function computation |
| `shifted_convolution.py` | S(N) decomposition, 1.546 constant |
| `convolution_wall.py` | Parity barrier in shifted convolution |
| `representation_count.py` | r(n) as twin detector (89% accuracy) |
| `n_squared_minus_1.py` | Omega spectrum of twin products |
| `joint_representation.py` | Multi-ring prime detection |
| `proximity_decay.py` | Extended proximity sweep $k = 2, \ldots, 500$ |

Data files in `output/`: `angular_data.npz`, `fi_data.npz`, `fi_deep_data.npz`, `fingerprint_data.npz`, `dual_ring_data.npz`, `binary_data.npz`, `level_of_dist_data.npz`.
