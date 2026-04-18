# Research Directions: Inverse Isomorphisms and Non-Sieve Angles

## Framing

The project has documented the parity barrier from eight angles (proof/07, section 6.4). Each angle is a tool-set: sieve methods, F-I bilinear cancellation, Maynard-Tao weights, Hecke characters, shifted convolution, representation counts, $n^2 - 1$ factorisation.

Two categories of candidate new angle remain worth cataloguing:

1. **Inverse-isomorphism angles.** Maps $\varphi: A \to B$ between arithmetic structures that have natural inverses. If an inverse isomorphism relates "the prime condition on $n$" to "the prime condition on $n+2$" without decoupling them into two independent sieves, the parity barrier (which applies one condition at a time) could in principle be sidestepped.

2. **Non-sieve global-alignment angles.** A function $f : \mathbb{N} \to X$ whose behaviour on primes is qualitatively different from its behaviour on composites, such that twin primes produce a detectable coherent signal when $f$ is applied across all integers. The question is whether there exists an $f$ that acts like a magnetic field on a box of nails: applied globally, it causes twin primes to align into a pattern visible without sieving.

This document catalogues candidates under both categories with viability verdicts. "Viability" is measured relative to what would be new -- candidates known to reduce to a sieve, or known to hit parity, are marked as covered.

## Category 1: Inverse isomorphisms

| # | Angle | Already used? | New leverage? |
|---|-------|---------------|---------------|
| I1 | Complex conjugation on $\mathbb{Z}[i]$, $\mathbb{Z}[\sqrt{-2}]$ | Yes, F-I and dual-ring | None |
| I2 | CRT isomorphism $(Z/q_1 q_2)^{\times} \cong (Z/q_1)^{\times} \times (Z/q_2)^{\times}$ | Yes, compatibility lemma | None |
| I3 | Multiplicative inversion $x \mapsto x^{-1} \pmod q$ | Yes, Kloosterman sums | None |
| I4 | Mobius/Dirichlet inversion $\hat f = 1/f$ in Dirichlet convolution | Yes, every sieve | None |
| I5 | Poisson/Fourier inversion on character sums | Yes, circle method | None |
| I6 | Biquadratic reciprocity pairing in $\mathbb{Z}[i]$ | Yes, inside F-I | None |
| I7 | Fricke / Atkin-Lehner involution on modular forms | Not tried directly | Limited: see below |
| I8 | Langlands correspondence (Galois $\leftrightarrow$ automorphic) | Not tried | Speculative |
| I9 | Serre/Poincare duality on the F-I surface | Not tried | Speculative |

### I7 (Fricke / Atkin-Lehner) -- comments

The F-I representation-counting series is

$$R(q) = \sum_{n \geq 0} r_F(n) q^n = \left(\sum_{a} q^{a^2}\right)\left(\sum_{b} q^{b^4}\right) = \theta(\tau) \cdot \theta_4(\tau).$$

$\theta(\tau)$ is a modular form of weight $1/2$ on $\Gamma_0(4)$ and has Fricke transform $\theta(-1/(4\tau)) = \sqrt{-2i\tau}\cdot \theta(\tau)$.

$\theta_4(\tau) = \sum q^{n^4}$ is not a modular form of any standard congruence subgroup. It is a "higher theta" whose transformation under $\tau \to -1/\tau$ involves elliptic integrals (a Dedekind-eta-like transform does not hold). The product $R(q)$ therefore does not admit a direct Atkin-Lehner involution.

Viability: low. Fricke-style dualities as usually formulated do not apply. Any modular-form handle on $R(q)$ would require embedding into a larger automorphic object, at which point it is effectively the Langlands angle (I8).

### I8 (Langlands) -- comments

Two potential handles:

1. An automorphic representation $\pi$ of $\mathrm{GL}_2/\mathbb{Q}$ or $\mathrm{GL}_4/\mathbb{Q}$ whose L-function has a pole or special value correlated with F-I twin primes. None is known.
2. The Hecke L-function angle (already explored in `hecke_connection.py` and ruled out adversarially: the angular correlation is a proximity effect, not twin-specific).

Viability: very low without new input from the Langlands program.

### I9 (Serre / Poincare duality on the F-I surface) -- comments

The F-I surface $S = \{(a, b, n) : a^2 + b^4 = n\}$ is smooth over an open subset of $\mathrm{Spec}(\mathbb{Z})$. Its etale cohomology admits Poincare duality $H^i_{\text{et}}(S) \cong H^{4-i}_{\text{et}}(S)^{\vee}(d)$ with Tate twist.

This is where algebraic-geometric inverse isomorphisms live. It is the framework Deligne used to prove the Weil bounds, which in turn power the F-I Kloosterman estimates already verified numerically here.

Viability: nonzero but requires an arithmetic-geometry programme beyond the scope of this project. The cohomological duality is present in the background of every estimate already used; the question is whether a specific pairing yields a twin-specific statement, which is currently out of reach computationally.

## Category 2: Non-sieve global-alignment angles

The user's analogy: a function applied to all integers that acts like a magnetic field on a box of nails, causing twin primes to align into a detectable pattern. The question is whether such a function exists that is not secretly a sieve.

| # | Candidate | Status |
|---|-----------|--------|
| N1 | Mobius / Liouville weighting (Sarnak-Chowla) | Tao-Teravainen results address $\mu$ cancellation but not prime clustering; does not produce twin signal |
| N2 | Hecke eigenvalues / Ramanujan tau (pair-correlation) | Covered by Hecke-L angle; proximity effect only |
| N3 | Random matrix / pair-correlation of zeros of $\zeta$ | Predicts distribution of gaps, does not certify infinitude of gap 2 |
| N4 | Ergodic / dynamical approaches to $\{p/q : p \text{ prime}\}$ | No known mechanism to separate twins |
| N5 | Circle method with non-classical phase | Explored via `circle_method.py`; major arcs explain the density, minor arcs are noise |
| N6 | Higher-order Gowers-uniformity norms | Green-Tao used this for arithmetic progressions. A Gowers-style statement for twins would be equivalent to the conjecture itself |
| N7 | Entropy / Fourier-uniformity methods (Tao 2016+) | Break the "Mobius-random" barrier; do not cross to the "primes-detect" side |

All category-2 candidates surveyed above are either equivalent to a sieve approach (just reformulated), or address the Mobius side without reaching the prime-clustering side, which is the parity barrier restated.

The honest position: no currently known global function $f : \mathbb{N} \to X$ makes twin primes emergent without being implicitly a sieve. The "shaking" metaphor is informal; its rigorous forms (Sarnak disjointness, Chowla conjectures, Gowers norms) have been worked on for decades without producing a twin prime detector.

## Where this leaves things

Of the candidates above, the ones that have not been explored in this project and are not clearly hopeless:

1. I9 (cohomological duality on the F-I surface). Requires arithmetic geometry not attempted here.
2. N6 (higher-order Gowers uniformity for primes). Requires tools from ergodic Ramsey theory.

Neither is likely to be made tractable by numerical computation alone. Both would fit a collaboration with analytic number theorists or arithmetic geometers rather than a continuation of the current computational programme.

## Category 3: Rate-ratio arguments

Framing: the raw twin-prime rate $\pi_2(N)/N$ goes to zero, so it is not a useful target. The right targets are rate ratios -- normalisations that remove the $(\log N)^{-2}$ decay so the ratio can have a positive limit.

If such a ratio $\rho(N)$ has a positive unconditional lower bound, $\liminf \rho(N) \geq c > 0$, and $\rho(N)$ is defined so that a positive limit implies $\pi_2(N) \to \infty$, the twin prime conjecture follows.

| # | Ratio | Hardy-Littlewood prediction | Provable lower bound? |
|---|-------|-----------------------------|----------------------|
| R1 | $\pi_2(N) \cdot (\log N)^2 / N$ | $\to 2C_2 \approx 1.32$ | No unconditional lower bound known. Computationally confirmed to $0.9982 \pm 0.0006$ (see `writeup.md` Section 2.4) |
| R2 | $\pi_2(N) / \pi(N)$ | $\to 0$ at rate $2C_2/\log N$ | No lower bound of the form $c / (\log N)^{1+\delta}$ known unconditionally |
| R3 | $\pi_2(N) / (\pi(N)^2 / N)$ | $\to 2C_2$ | Equivalent to R1 up to PNT |
| R4 | $\pi_{2,\text{weak}}(N) / \pi(N)$ where $\pi_{2,\text{weak}}$ counts primes $p$ with $p+2$ prime or semiprime | Positive constant | Proved by Chen (1973): $\pi_{2,\text{weak}}(N) \gg N/(\log N)^2$. Does not separate twins from $P_2$-twins |
| R5 | $\pi_{\leq 246}(N) \cdot (\log N)^2 / N$ where $\pi_{\leq 246}$ counts primes in gap-$\leq 246$ pairs | Positive constant | Maynard-Tao (2014): $\pi_{\leq 246}(N) \to \infty$. Does not isolate gap $= 2$ |

Verdict: all five candidate ratios point at the same mathematical fact. If any ratio whose positivity implies twins has an unconditional positive lower bound, the conjecture follows. Chen's result (R4) is the closest published unconditional statement: it bounds below a broader ratio (twins plus $P_2$-twins) and does not separate the two.

One concrete open sub-problem inside this framing: is $\pi_2(N) / \pi_{2,\text{weak}}(N)$ bounded below? If this ratio is bounded below by a positive constant, Chen's result gives twin primes immediately. The parity barrier prevents known techniques from separating primes from $P_2$-almost-primes with any positive density, which is why this ratio has no lower bound.

In other words: Chen's theorem plus a separation lower bound would close the twin prime conjecture. The separation lower bound is the parity barrier.

A variation that could be computed: track the inter-twin gaps $g_i = p_{i+1}^{\text{twin}} - p_i^{\text{twin}}$. Hardy-Littlewood predicts $g_i \sim (\log p_i)^2$ on average. If $g_i$ had a provable sub-polynomial upper bound unconditionally, a ratio argument via R1 could close. No such bound is currently known; this is a concrete restatement of the problem.

## Computational result: extended proximity control

The existing `hecke_separation_test.py` ran the adversarial proximity control only for gaps $\{2, 4, 6, 8, 10, 12, 20, 30, 50, 100\}$ and concluded the $k = 2$ correlation was not special. This finding is retested more carefully in `scripts/proximity_decay.py`:

- Gaps swept: $k = 2, 4, 6, \ldots, 500$ (250 points).
- Primes $p \in [3, 10^7]$ with $p \equiv 1, 3 \pmod 8$ and $p = c^2 + 2d^2$ representable.
- Fit: $C(k) \approx A / \sqrt{k} + B$ with $k = 2$ excluded from the fit.
- Result: $A = -0.0024$, $B = 0.8108$. The $k = 2$ residual is $+0.0003$, $z = +0.17$.

No residual twin-specific signal. The adversarial ruling is confirmed: the angular correlation at $k = 2$ is fully explained by the proximity decay curve. See `output/proximity_decay.png`.

## Where this leaves things

Of the 20 candidate angles catalogued across the three categories, none is both unexplored and clearly tractable by computation alone. The untested ones (I7 Fricke, I8 Langlands, I9 Serre duality, N6 Gowers uniformity) require mathematical input beyond what the current project is configured to produce.

A productive reframe for further work: treat the project as producing a dataset and a set of numerical controls that can be cited by others, rather than as a path to a proof. The computational findings (growth rate, singular series, Kloosterman constant, adversarial rulings) stand on their own and are reusable.
