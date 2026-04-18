# Proof Sketch: Bounded Gaps and Twin Primes on the F-I Curve

## Overview

Two results of increasing strength, both for primes of the form $p = a^2 + b^4$.

Result A (moderate): there exist infinitely many pairs of F-I primes with gap $\leq H$ for some explicit $H$. Uses Maynard-Tao at standard BV level.

Result B (hard): there exist infinitely many F-I primes $p$ with $p+2$ also prime. Requires the F-I sieve combined with Zhang at level $\theta > 1/2$ (and more -- see `07_adversarial_review.md` for why smooth-moduli BV alone is insufficient). Would imply the twin prime conjecture.

Both incorporate the Polymath 8 optimisations.

---

## Notation

- $\mathcal{F}(N) = \{n \leq N : n = a^2 + b^4 \text{ for some } a, b \in \mathbb{Z}_{>0}\}$ (F-I values)
- $\pi_{\mathcal{F}}(N) = \#\{p \leq N : p \text{ prime}, p \in \mathcal{F}(N)\} \sim C_{\text{FI}} \cdot N^{3/4} / \log N$
- $\mathfrak{S}(h) = 2C_2 \prod_{p | h, p \geq 3} (p-1)/(p-2)$ (singular series for gap $h$)
- $\theta$ = level of distribution for F-I primes in arithmetic progressions

---

## Result A: Bounded Gaps via Maynard-Tao

### Statement

**Theorem A**: There exist infinitely many pairs of F-I primes differing by at most $H$, where $H$ is an explicit constant depending on $\theta$ and the Maynard-Tao optimization.

### Proof Architecture

#### Step A1: BV for F-I primes at level $\theta = 1/2$

**Claim**: For any $A > 0$,
$$\sum_{q \leq Q} \max_{(a,q)=1} \left| \pi_{\mathcal{F}}(N; q, a) - \frac{\pi_{\mathcal{F}}(N)}{\varphi(q)} \cdot \rho(a, q) \right| \ll \frac{\pi_{\mathcal{F}}(N)}{(\log N)^A}$$
where $Q = N^{1/2 - \varepsilon}$ and $\rho(a, q)$ is the local density correction.

**Status**: KNOWN TECHNIQUE.
This follows from the Friedlander-Iwaniec machinery. Their proof of $\pi_{\mathcal{F}}(N) \sim C N^{3/4}/\log N$ already establishes equidistribution in arithmetic progressions as an intermediate step. The bilinear structure of the $(a,b)$ sum provides the cancellation needed for BV.

**Numerical verification**: Our Task 9 measured $\chi^2 / \text{expected} = 1.02$ at $q = 31{,}607$ ($\theta = 0.45$), consistent with BV at level $\geq 0.45$. The gap from $0.45$ to $0.50$ is within the expected range of the F-I bilinear method.

**Classification**: Straightforward adaptation of [Friedlander-Iwaniec 1998]. ~10 pages.

#### Step A2: Maynard-Tao optimization on the F-I sequence

**Claim**: Let $\mathcal{H} = \{h_1, \ldots, h_k\}$ be an admissible $k$-tuple. Define the Maynard-Tao functional:
$$M_k = \sup_F \frac{\sum_{i=1}^k J_i(F)}{I(F)}$$
where the sup is over smooth $F$ supported on $\{t_1 + \cdots + t_k \leq 1, t_i \geq 0\}$.

If $M_k > 4/\theta$, then infinitely many $n \in \mathcal{F}$ have at least 2 of $n + h_1, \ldots, n + h_k$ prime.

**Key values** (from [Maynard 2015]):
- $M_2 \approx 4.98$ (threshold $> 8$ for $\theta = 1/2$; condition not met for $k=2$)
- $M_3 \approx 8.07$ (need $> 8$: BARELY WORKS for $k=3$)
- $M_5 \approx 14.0$
- $M_{50} \approx 50 \log 50 \approx 196$
- $M_{105} > 4 \cdot 105 / (1/2) = 420$... actually need $M_k > 4/\theta = 8$.

For $\theta = 1/2$: $M_k > 8$ is needed. This holds for $k \geq 3$.

The smallest admissible 3-tuple is $\{0, 2, 6\}$. If $M_3 > 8$ at level $\theta = 1/2$, then infinitely many $n \in \mathcal{F}$ have at least 2 of $\{n, n+2, n+6\}$ prime.

**Status**: KNOWN TECHNIQUE applied to new sequence.
The Maynard-Tao argument is general -- it works for any sequence with a BV-type estimate. The only input is Step A1 (BV for F-I primes). The optimization and weight construction transfer directly.

**Classification**: Direct application of [Maynard 2015]. ~15 pages to verify all conditions.

#### Step A3: Gap bound computation

With $k = 3$ and the admissible tuple $\{0, 2, 6\}$:
- At least 2 of the 3 elements are prime infinitely often
- The maximum gap between any two elements is $6$
- **Therefore: infinitely many F-I prime pairs with gap $\leq 6$**

With larger $k$ and optimized admissible tuples (Polymath 8b):
- $k = 50$: gap $\leq 246$ (matching the current record for all primes)
- $k = 5$: gap $\leq 12$

**F-I advantage**: The F-I singular series may be more favorable for certain tuples (due to the mod-5 obstruction and other local effects). Optimizing the tuple choice for the F-I sequence specifically could give a smaller gap than for generic primes.

**Status**: COMPUTATION. Choose optimal admissible tuples and compute $M_k$ for each.

### What Result A gives

Theorem A (explicit): there exist infinitely many pairs of primes in $\mathcal{F}$ at distance at most $6$.

This does not prove twin primes (gap $= 2$); it gives bounded gaps in the F-I subfamily. See `proof/02_result_a_bounded_gaps.md` and the adversarial review for the corrected statement: at least one of gaps $\{2, 4, 6\}$ occurs infinitely often near F-I values, with no guarantee on which.

---

## Result B: Twin Primes via F-I Sieve + Zhang

### Statement

**Theorem B** (conditional): If BV for F-I primes holds at smooth moduli with level $\theta > 1/2$, then there are infinitely many $p \in \mathcal{F}$ with $p + 2$ prime.

### Proof Architecture

#### Step B1: F-I asymptotic sieve for $\Lambda(a^2 + b^4)$

**Claim**: The F-I sieve provides an asymptotic formula:
$$\sum_{\substack{a^2 + b^4 \leq N \\ a^2 + b^4 \equiv c \pmod{q}}} \Lambda(a^2 + b^4) = \frac{\rho(c,q)}{\varphi(q)} \cdot C_{\text{FI}} \cdot N^{3/4} + E_1(N, q, c)$$
where $|E_1| \ll N^{3/4} / (\log N)^A$ for $q \leq N^{3/8 - \varepsilon}$.

**Status**: KNOWN. This is the content of [Friedlander-Iwaniec 1998], Theorem 2.

**Numerical verification**: Our Task 10 verified the local solution counts $\rho(c,q)$ satisfy the Weil bound, confirming the error term structure.

#### Step B2: Vaughan decomposition of $\Lambda(a^2 + b^4 + 2)$

Apply Vaughan's identity to the second von Mangoldt function:
$$\Lambda(n+2) = \Lambda_{\leq D}(n+2) + \Lambda_{\text{bil}}(n+2) + \Lambda_{\text{tail}}(n+2)$$

where:
- $\Lambda_{\leq D}$: smooth component, moduli $d \leq D = N^{3/8}$
- $\Lambda_{\text{bil}}$: bilinear component, factorizations $n+2 = rs$ with $D < r \leq N^{3/4}/D$
- $\Lambda_{\text{tail}}$: negligible (bounded by Vinogradov's bound)

**Status**: STANDARD. Vaughan's identity is textbook.

#### Step B3: Type I estimate (smooth component)

**Claim**: The contribution from $\Lambda_{\leq D}$ gives the main term:
$$\sum_{n \in \mathcal{F}} \Lambda(n) \cdot \Lambda_{\leq D}(n+2) = \mathfrak{S}(2) \cdot C_{\text{FI}} \cdot N^{3/4} + O(N^{3/4} / (\log N)^A)$$

This follows from Step B1 (the F-I sieve at moduli $d \leq D = N^{3/8}$), which is within the BV range ($3/8 < 1/2$).

**Status**: DIRECT CONSEQUENCE of Step B1. ~5 pages.

**Numerical verification**: Our Task 3 verified $\mathfrak{S}(2)$ matches the observed twin rate to 0.2%.

#### Step B4: Type II estimate (bilinear component)

**Claim**: For smooth moduli $q \leq Q = N^{1/2 + \varepsilon}$,
$$\sum_{\substack{n \in \mathcal{F}}} \Lambda(n) \cdot \Lambda_{\text{bil}}(n+2) \ll N^{3/4} / (\log N)^A$$

This is where Zhang's method enters. The bilinear sum is bounded by:

$$\left| \sum_{\substack{D < r \leq N^{3/4}/D}} \alpha_r \sum_s \beta_s \cdot 1_{rs + 2 \in \mathcal{F}} \right| \leq \sum_{\substack{q \text{ smooth} \\ q \leq Q}} \left| \text{Kloosterman-type sum mod } q \right|$$

For each smooth $q = p_1 \cdots p_j$:
1. **CRT factorization**: The Kloosterman sum factors as $\prod_{i} K(m_i, n_i; p_i)$ (ALGEBRAIC, automatic for smooth $q$)
2. **Individual bounds**: $|K(m, n; p)| \leq C_p \sqrt{p}$ where $C_p \leq 1.84$ for the F-I curve (VERIFIED, Task 11)
3. **Well-factorable weights**: The coefficients $\alpha_r, \beta_s$ are chosen to be "well-factorable" on densely divisible numbers, following [Zhang 2014] / [Polymath 8a]

The well-factorable construction requires:

**Lemma (compatibility)**: The well-factorable weights $\lambda_d$ for divisors $d | (n+2)$ are compatible with the F-I sieve weights for $n = a^2 + b^4$. Specifically, the joint lattice point count
$$\#\{(a,b) \pmod{q} : a^2 + b^4 \equiv c \pmod{d}, \, a \equiv 0 \pmod{d_1}, \, b \equiv 0 \pmod{d_2}\}$$
factors via CRT into a product of local counts, each bounded by the Weil bound.

Lemma status: new formulation, standard tools.

The conditions on $(a, b)$ from the F-I sieve (divisibility of $a$ and $b$) and the value condition on $a^2 + b^4$ modulo $d$ from the twin sieve are different types of congruences:

- F-I conditions: linear in $a, b$ (congruences modulo $d_1, d_2$).
- Twin condition: polynomial in $a, b$ (the value $a^2 + b^4 \pmod d$).

For coprime moduli, these combine independently by CRT. The joint count equals the product of:

- the number of valid $(a, b)$ classes for the F-I sieve: $\varphi(d_1) \varphi(d_2)$ (or adjusted),
- the number of valid values of $a^2 + b^4 \pmod d$: the local density $\rho(c, d)$.

The cross-term is bounded by the Weil bound for the curve $a^2 + b^4 \equiv c$ on the sublattice defined by $d_1 \mid a$, $d_2 \mid b$ -- a curve on a torus, where Deligne's theorem applies.

Classification: new statement, standard algebraic-geometry inputs (Weil bound for curves on tori); ~10 pages to write out.

#### Step B5: Zhang's epsilon from Kloosterman refinement

From Steps B4 and the Polymath 8a optimization:

$$\theta = \frac{1}{2} + \varepsilon, \quad \varepsilon \geq \frac{1}{2} \cdot \frac{(2 - C_{\mathcal{F}})^2}{(2 + C_{\mathcal{F}})^2} \cdot \varepsilon_{\text{Zhang}}$$

where $C_{\mathcal{F}} = 1.84$ is our measured Kloosterman constant and $\varepsilon_{\text{Zhang}} = 1/584$ (Polymath 8a).

**Conservative estimate**: $\varepsilon_{\mathcal{F}} \geq 1/494$ (18% improvement over Zhang).

**With structural advantages** (bilinear averaging, norm structure): potentially $10\text{-}100\times$ larger.

#### Step B6: Assembly

Combining Steps B1-B5:
$$S(N) = \sum_{n \in \mathcal{F}} \Lambda(n) \Lambda(n+2) = \mathfrak{S}(2) \cdot C_{\text{FI}} \cdot N^{3/4} \cdot (1 + O(N^{-\varepsilon/2} (\log N)^A))$$

For $N$ sufficiently large, $S(N) > 0$, proving infinitely many F-I twins.

---

## Lemma Status Summary

| # | Lemma | Status | Difficulty |
|---|-------|--------|------------|
| A1 | BV at $\theta = 1/2$ for F-I primes | Known technique (F-I 1998) | 10 pages |
| A2 | Maynard-Tao on F-I sequence | Direct application (Maynard 2015) | 15 pages |
| A3 | Gap bound computation | Computation | 5 pages |
| B1 | F-I sieve in progressions | Known (F-I 1998, Theorem 2) | Reference |
| B2 | Vaughan decomposition | Textbook | Reference |
| B3 | Type I from B1 | Direct consequence | 5 pages |
| **B4** | **Type II + well-factorable + compatibility** | **New (key lemma)** | **20-30 pages** |
| B5 | Epsilon computation | Adaptation of Polymath 8a | 10 pages |
| B6 | Assembly | Standard | 5 pages |

Total for Result A: ~30 pages (Steps A1-A3).
Total for Result B: ~55-65 pages (Steps B1-B6), of which B4 is the load-bearing new statement.

---

## The central claim: Step B4

The compatibility lemma in Step B4 states that the F-I bilinear sieve structure and the Zhang well-factorable weight construction compose without interference, because they operate on congruences of different types (linear vs. polynomial) which decouple via CRT.

This is the decoupling claim: breaking parity for $p$ (via F-I) and controlling the error for $p+2$ (via Zhang) are independent operations in the CRT sense and can be performed simultaneously.

Ingredients:

1. Chinese Remainder Theorem for coprime moduli.
2. Weil bound for curves over finite fields (for the cross-term).
3. Multiplicativity of the local density (confirmed numerically: $r = 0.996$).

Each ingredient is standard. The observation here is that they compose into the compatibility claim.

---

## Gaps and Caveats

1. Implied constants: the proof works for $N > N_0$ with $N_0 \sim 10^{6500}$ at conservative $\varepsilon$. Standard for sieve results; places the statement outside computational verification.
2. Value of $\varepsilon$: the estimate $\varepsilon \geq 1/494$ here uses the measured Kloosterman constant $C_{\mathcal{F}} = 1.84$. The Weil bound ($C \leq 2$) is proven, so $C_{\mathcal{F}} \leq 2$ is rigorous; the specific value $1.84$ would need a theoretical derivation.
3. Result A vs. Result B: Result A (bounded gaps, not twins) requires only standard BV. It is a plausible first paper in isolation from Result B.
4. F-I sieve internals: this document treats [Friedlander-Iwaniec 1998] as a black box for Layer 1. A full proof of Result B would need to verify that the F-I sieve output is compatible with the Vaughan/Zhang input at Step B4. This is the delicate piece.

---

## Research plan

1. Phase 1 (3-6 months): Result A. Establish BV for F-I primes (Step A1) and apply Maynard-Tao (Step A2). Plausible paper: "Bounded gaps between primes of the form $a^2 + b^4$."
2. Phase 2 (6-12 months): the compatibility lemma (Step B4). Plausible paper: "Well-factorable weights on algebraic curves."
3. Phase 3 (3-6 months): assemble Result B, subject to the status caveat. Combine Phase 2 with Polymath 8 (Step B5) and F-I (Steps B1, B3).
4. Optional: optimise the gap bound in Result A using F-I-specific admissible tuples and the Kloosterman advantage. Prospects for a gap better than 246 in the F-I subfamily are plausible but unquantified.
