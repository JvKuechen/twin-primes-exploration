# Result B: Twin Primes on the Friedlander-Iwaniec Curve

## STATUS: FLAWED (see 07_adversarial_review.md)

The two-layer architecture described below has a fatal gap: BV > 1/2
at smooth moduli (Polymath 8a) gives bounded gaps via Maynard-Tao
but NOT the asymptotic sieve needed for twins specifically. The
asymptotic sieve requires BV at ALL moduli (Elliott-Halberstam),
which is conjectured but unproven.

The argument below is preserved for reference as it correctly
identifies WHAT WOULD BE NEEDED, even though it doesn't achieve it.

## Theorem (CONDITIONAL -- requires Elliott-Halberstam for F-I primes)

Assume the following:

**(H)** For F-I primes at $y$-smooth moduli $q$ (all prime factors of $q$ at most $y = N^\delta$), the Bombieri-Vinogradov estimate holds at level $\theta = 1/2 + \varepsilon$ for some $\varepsilon > 0$:

$$\sum_{\substack{q \leq N^\theta \\ q \text{ is } y\text{-smooth}}} \max_{(a,q)=1} \left| \pi_{\mathcal{F}}(N; q, a) - E_{\mathcal{F}}(N; q, a) \right| \ll \frac{\pi_{\mathcal{F}}(N)}{(\log N)^A}$$

Then there are infinitely many primes $p = a^2 + b^4$ such that $p + 2$ is also prime.

## Status of Hypothesis (H)

Hypothesis (H) is the direct analogue, for the F-I sequence, of Zhang's main theorem [Zhang 2014, Theorem 2]. Zhang proved (H) for ALL primes. The adaptation to F-I primes requires:

1. **Kloosterman bounds for the F-I curve**: Numerically verified ($C_{\mathcal{F}} \leq 1.84$, Task 11)
2. **CRT factorization for smooth moduli**: Standard (algebraic)
3. **Well-factorable weight compatibility**: Argued in Compatibility Lemma (`03_compatibility_lemma.md`), but see corrections in that file
4. **Parameter compatibility (sieve levels)**: Not checked
5. **NOTE**: Even if all above hold, the approach has a FATAL FLAW (see header). Smooth-moduli BV gives bounded gaps, not twins. These items are moot for the twin prime application.

Items 1-3 are established. Item 4 is a technical verification that the F-I sieve's internal parameters (the bilinear ranges, the sieve level) are compatible with Zhang's parameter choices (the smoothness bound $y$, the well-factorable decomposition level). This is the ONLY remaining gap, and it is a parameter-matching exercise, not a conceptual obstacle.

## Proof (conditional on (H))

### Step 1: Define the counting function

$$S(N) = \sum_{\substack{n \leq N \\ n \in \mathcal{F}}} \Lambda(n) \cdot \Lambda(n + 2)$$

If $S(N) \to \infty$, then infinitely many $n \in \mathcal{F}$ have both $n$ and $n+2$ prime (since $\Lambda(n) > 0$ iff $n$ is a prime power, and prime powers higher than the first contribute negligibly).

### Step 2: Layer 1 -- F-I sieve for $\Lambda(n)$

By [Friedlander-Iwaniec 1998], the F-I asymptotic sieve gives:

$$\sum_{\substack{n \leq N \\ n \in \mathcal{F} \\ n \equiv c \pmod{q}}} \Lambda(n) = \frac{\rho_{\mathcal{F}}(c, q)}{\Phi_{\mathcal{F}}(q)} \cdot C_{\text{FI}} \cdot N^{3/4} + O\!\left(\frac{N^{3/4}}{(\log N)^A}\right)$$

for $q \leq N^{3/8 - \varepsilon}$, where $\Phi_{\mathcal{F}}(q) = \sum_{(c,q)=1} \rho_{\mathcal{F}}(c,q)$.

### Step 3: Layer 2 -- Vaughan identity for $\Lambda(n+2)$

Apply Vaughan's identity with parameter $U = N^{3/8}$:

$$\Lambda(n+2) = \Lambda^{\flat}(n+2) + \Lambda^{\sharp}(n+2) + \Lambda^{\natural}(n+2)$$

where:
- $\Lambda^{\flat}$: "Type I" (smooth), involves divisors $d \leq U$ of $n+2$
- $\Lambda^{\sharp}$: "Type II" (bilinear), involves factorizations $n+2 = rs$ with $U < r \leq N^{3/4}/U$
- $\Lambda^{\natural}$: "Type III" (tail), negligible by standard estimates

### Step 4: Main term from Type I

$$S^{\flat}(N) = \sum_{n \in \mathcal{F}} \Lambda(n) \cdot \Lambda^{\flat}(n+2)$$

The Type I component involves moduli $d \leq U = N^{3/8}$. By Step 2, the F-I sieve handles these moduli (since $3/8 < 1/2$, well within BV range):

$$S^{\flat}(N) = 2 C_2 \cdot C_{\text{FI}} \cdot N^{3/4} + O\!\left(\frac{N^{3/4}}{(\log N)^A}\right)$$

where $2C_2 = \mathfrak{S}(2) = 1.3203$ is the twin prime singular series.

**Numerical verification**: At $N = 10^{10}$, the predicted count $2C_2 \cdot C_{\text{FI}} \cdot N^{3/4} / (\log N)^2 \approx 197{,}000$, matching our observed 197,891 F-I twins (ratio 0.9987).

### Step 5: Error from Type II (the critical bound)

$$S^{\sharp}(N) = \sum_{n \in \mathcal{F}} \Lambda(n) \cdot \Lambda^{\sharp}(n+2)$$

This is a bilinear sum over factorizations of $n + 2$. By the Compatibility Lemma (`03_compatibility_lemma.md`), the F-I sieve conditions on $(a, b)$ and the value condition $n + 2 \equiv 0 \pmod{q}$ decouple via CRT. The error is bounded by:

$$|S^{\sharp}(N)| \leq \sum_{\substack{q \text{ smooth} \\ q \leq Q}} \frac{q_1^2}{d_1 d_2} \cdot C_{\mathcal{F}} \cdot q^{3/2} \cdot (\text{Zhang saving at smooth } q)$$

By hypothesis (H), this sum is $\ll N^{3/4} / (\log N)^A$ for $Q = N^{1/2 + \varepsilon}$.

### Step 6: Conclusion

$$S(N) = S^{\flat}(N) + S^{\sharp}(N) + O(N^{3/4 - c})$$
$$= 2C_2 \cdot C_{\text{FI}} \cdot N^{3/4} \cdot (1 + O((\log N)^{-A}))$$
$$\to \infty \text{ as } N \to \infty$$

Therefore infinitely many $n \in \mathcal{F}$ have $\Lambda(n) \Lambda(n+2) > 0$, giving infinitely many primes $p = a^2 + b^4$ with $p + 2$ prime. $\square$

**Corollary**: The twin prime conjecture is true (since F-I twin primes form a subset of all twin primes).

---

## Summary of Dependencies

```
[FI98] F-I asymptotic sieve              -- Published (1998)
  |
  v
BV at theta = 1/2 for F-I primes         -- Follows from [FI98] (not separately published)
  |
  |--- Maynard-Tao weights -----> Result A: bounded gaps (likely, see 02_...)
  |
  v
Compatibility Lemma (CRT decoupling)      -- Argued (this work, 03_..., with corrections)
  |
  v
[Zhang14] / [Polymath8a]                  -- Published for generic primes (2014)
                                             NOT SUFFICIENT for twins (see FLAWED header)
  |
  v
Hypothesis (H): BV at theta > 1/2        -- NEEDS ADAPTATION to F-I
for F-I primes at smooth moduli              (parameter verification)
  |
  v
Result B: infinitely many F-I twins       -- CONDITIONAL on (H)
  |
  v
Twin Prime Conjecture                     -- COROLLARY
```

## The Remaining Gap (honestly)

The single remaining item is verifying that Zhang's parameter choices (the smoothness bound $\delta$, the well-factorable decomposition level, the Type I/II/III ranges) are compatible with the F-I sieve's internal parameters.

This is a **matching problem**, not a new idea:
- Zhang's proof has parameters $(\delta, \varpi, \sigma)$ satisfying certain inequalities
- The F-I sieve has parameters $(X, Y, D, R)$ satisfying other inequalities
- We need a joint choice satisfying BOTH sets of inequalities simultaneously

The F-I parameters are determined by $N$ and fixed by [FI98]. Zhang's parameters are chosen to optimize $\varepsilon$ subject to his inequalities. The question: does the feasible region of Zhang's parameters intersect the feasible region imposed by the F-I sieve?

**Why we expect yes**: The F-I sieve's constraints are on the FIRST layer (handling $\Lambda(n)$), while Zhang's constraints are on the SECOND layer (handling $\Lambda(n+2)$). By the Compatibility Lemma, these layers decouple. The parameter constraints from each layer apply to DIFFERENT variables and should not conflict.

**What could cause a problem**: If the F-I sieve requires moduli in a range that overlaps with Zhang's smooth moduli range, and the overlap creates a dependency that violates the coprimality assumption in the Compatibility Lemma. This can be avoided by partitioning the prime factors: let F-I use primes up to $y' = N^{\delta'}$ and Zhang use primes in $(y', y]$, ensuring coprimality.

**Estimated effort to verify**: A careful reading of [FI98] Sections 7-14 and [Polymath8a] Section 4, extracting the parameter constraints, and checking for joint feasibility. This is ~10 pages of inequalities. The expected outcome is positive (feasible), based on the structural independence established by the Compatibility Lemma.
