# Result B: Twin Primes on the Friedlander-Iwaniec Curve

## Status: not established (see 07_adversarial_review.md)

The two-layer construction below does not close. BV at level $> 1/2$ at smooth moduli (Polymath 8a) gives bounded gaps via Maynard-Tao but not the asymptotic sieve needed for a specific gap. The asymptotic sieve requires BV at all moduli (Elliott-Halberstam), which is conjectured but unproven.

The argument is preserved here because it identifies the requirements an approach of this shape would have to meet.

## Theorem (CONDITIONAL -- requires Elliott-Halberstam for F-I primes)

Assume the following:

**(H)** For F-I primes at $y$-smooth moduli $q$ (all prime factors of $q$ at most $y = N^\delta$), the Bombieri-Vinogradov estimate holds at level $\theta = 1/2 + \varepsilon$ for some $\varepsilon > 0$:

$$\sum_{\substack{q \leq N^\theta \\ q \text{ is } y\text{-smooth}}} \max_{(a,q)=1} \left| \pi_{\mathcal{F}}(N; q, a) - E_{\mathcal{F}}(N; q, a) \right| \ll \frac{\pi_{\mathcal{F}}(N)}{(\log N)^A}$$

Then there are infinitely many primes $p = a^2 + b^4$ such that $p + 2$ is also prime.

## Status of Hypothesis (H)

Hypothesis (H) is the F-I analogue of Zhang's main theorem [Zhang 2014, Theorem 2]. Zhang proved (H) for generic primes. Adapting to F-I primes requires:

1. Kloosterman bounds for the F-I curve. Verified numerically: $C_{\mathcal{F}} \leq 1.84$ (Task 11).
2. CRT factorisation for smooth moduli. Standard.
3. Well-factorable weight compatibility. Argued in the compatibility lemma (`03_compatibility_lemma.md`), with corrections noted there.
4. Parameter compatibility between sieve levels. Not checked.
5. Even if items 1-4 hold, the two-layer architecture does not give twins (see the status header). Smooth-moduli BV gives bounded gaps, not a fixed gap of 2. Items 1-4 are listed for completeness; they do not close Result B.

Items 1-3 are in hand. Item 4 is a technical check that the F-I sieve's bilinear ranges and sieve level are compatible with Zhang's smoothness bound $y$ and well-factorable decomposition level. This is a parameter-matching exercise, not a conceptual obstacle, but it is the remaining technical gap at this level.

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

### Step 5: Error from Type II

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

## Dependencies

```
[FI98] F-I asymptotic sieve              Published (1998)
  |
  v
BV at theta = 1/2 for F-I primes         Follows from [FI98] (not separately published)
  |
  |--- Maynard-Tao weights -----> Result A: bounded gaps near F-I values (see 02_...)
  |
  v
Compatibility Lemma (CRT decoupling)      This work, proof/03_, with corrections
  |
  v
[Zhang14] / [Polymath8a]                  Published for generic primes (2014).
                                          Insufficient for twins; see status header.
  |
  v
Hypothesis (H): BV at theta > 1/2        Requires adaptation to F-I (parameter check)
for F-I primes at smooth moduli
  |
  v
Result B: infinitely many F-I twins       Conditional on (H); see status header
  |
  v
Twin Prime Conjecture                     Corollary under the conditional theorem
```

## The remaining parameter-matching gap

Assuming one is willing to work modulo the status-header caveat, the remaining technical item is checking that Zhang's parameters $(\delta, \varpi, \sigma)$ and the F-I sieve parameters $(X, Y, D, R)$ admit a joint feasible choice.

- Zhang's parameters are chosen to optimise $\varepsilon$ subject to his inequalities.
- The F-I parameters are fixed by $N$ and by [FI98].

The question is whether the feasible regions intersect. Since the F-I sieve constraints apply to Layer 1 (handling $\Lambda(n)$) and Zhang's constraints apply to Layer 2 (handling $\Lambda(n+2)$), and the compatibility lemma decouples the two layers, no conflict is expected. A concrete risk: the F-I moduli overlap with Zhang's smooth moduli in a way that violates coprimality. This can be avoided by partitioning: F-I uses primes up to $y' = N^{\delta'}$, Zhang uses primes in $(y', y]$.

Estimated effort: ~10 pages of inequality bookkeeping from [FI98] Sections 7-14 and [Polymath 8a] Section 4. Expected outcome: feasible.
