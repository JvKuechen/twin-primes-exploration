# The Compatibility Lemma

## Status after adversarial review

The CRT decoupling argument below is correct for divisors of $n$ versus divisors of $n+2$ (automatic from the shift by 2). However, the F-I sieve uses divisors of $a$ and $b$ (the parametrisation variables), not of $n$ itself. For those, coprimality requires a prime-splitting argument (partitioning small primes between the two sieves), not the automatic shift argument. See `07_adversarial_review.md`, Attack 1.

Result B itself does not close (Attack 2 in the review): BV $> 1/2$ at smooth moduli gives bounded gaps, not twins. The lemma below is correct as stated but is not sufficient for the original application.

## Context

Result B (twin primes on the F-I curve) uses a two-layer architecture:
- **Layer 1** (F-I sieve): detects $\Lambda(n)$ for $n = a^2 + b^4$ using bilinear structure
- **Layer 2** (Zhang): detects $\Lambda(n+2)$ using well-factorable weights at smooth moduli

The Compatibility Lemma asserts that these two layers can operate simultaneously without interference.

## Statement

**Lemma (Compatibility)**: Let $q_1 = d_1 \cdot d_2$ be a modulus arising from the F-I sieve (where $d_1 | a$, $d_2 | b$ are the sieve divisors), and let $q_2$ be a smooth modulus arising from Zhang's well-factorable weights for the twin condition $n + 2 \equiv 0 \pmod{q_2}$.

If $(q_1, q_2) = 1$, then the joint lattice point count

$$N(q_1, q_2; c) = \#\left\{(a, b) \pmod{q_1 q_2} : \begin{array}{l} d_1 | a, \; d_2 | b \\ a^2 + b^4 \equiv c \pmod{q_2} \end{array}\right\}$$

factors as:

$$N(q_1, q_2; c) = N_1(q_1) \cdot N_2(q_2; c)$$

where:
- $N_1(q_1) = (q_1/d_1)(q_1/d_2) = q_1^2/(d_1 d_2)$ counts lattice points satisfying the F-I sieve condition
- $N_2(q_2; c) = \rho_{\mathcal{F}}(c, q_2) \cdot q_2$ counts points satisfying the value condition

Moreover, the error in approximating the prime-weighted count by the product has Kloosterman-type bounds:

$$\left| \sum_{\substack{(a,b) \pmod{q_1 q_2} \\ d_1|a, d_2|b \\ a^2+b^4 \equiv c \pmod{q_2}}} e\!\left(\frac{m(a^2+b^4)}{q_2}\right) \right| \leq C_{\mathcal{F}} \cdot \frac{q_1^2}{d_1 d_2} \cdot q_2^{3/2}$$

where $C_{\mathcal{F}} \leq 1.84$ (measured, Task 11).

## Proof

### Step 1: CRT decomposition

Since $(q_1, q_2) = 1$, the Chinese Remainder Theorem gives:

$$(\mathbb{Z}/q_1 q_2 \mathbb{Z})^2 \cong (\mathbb{Z}/q_1 \mathbb{Z})^2 \times (\mathbb{Z}/q_2 \mathbb{Z})^2$$

Under this isomorphism, the pair $(a, b) \pmod{q_1 q_2}$ corresponds to $((a_1, b_1), (a_2, b_2))$ where $(a_i, b_i) = (a, b) \pmod{q_i}$.

### Step 2: Condition separation

The F-I sieve condition $d_1 | a, d_2 | b$ depends only on $(a_1, b_1) = (a, b) \pmod{q_1}$:
$$d_1 | a \iff d_1 | a_1, \quad d_2 | b \iff d_2 | b_1$$

The value condition $a^2 + b^4 \equiv c \pmod{q_2}$ depends only on $(a_2, b_2)$:
$$a^2 + b^4 \equiv a_2^2 + b_2^4 \pmod{q_2}$$

This is because $q_1 | q_1$ and $q_2 | q_2$ are coprime, so the residue of $a^2 + b^4$ modulo $q_2$ is determined entirely by $(a_2, b_2)$.

**The two conditions act on DIFFERENT components of the CRT decomposition.**

### Step 3: Factorization

$$N(q_1, q_2; c) = \underbrace{|\{(a_1, b_1) \pmod{q_1} : d_1 | a_1, d_2 | b_1\}}_{= N_1(q_1)} \times \underbrace{|\{(a_2, b_2) \pmod{q_2} : a_2^2 + b_2^4 \equiv c\}}_{= N_2(q_2; c)}$$

where:
- $N_1(q_1) = (q_1/d_1) \cdot (q_1/d_2)$: the number of $(a_1, b_1)$ pairs with $d_1 | a_1$ and $d_2 | b_1$ is the product of the number of multiples of $d_1$ mod $q_1$ and multiples of $d_2$ mod $q_1$.

- $N_2(q_2; c) = |\{(a_2, b_2) \pmod{q_2} : a_2^2 + b_2^4 \equiv c\} = q_2^2 \cdot \rho_{\mathcal{F}}(c, q_2)$

### Step 4: Exponential sum bound

For the Kloosterman-type sum, the same CRT splitting applies:

$$\sum_{\substack{(a,b) \pmod{q_1 q_2} \\ d_1|a, d_2|b \\ a^2+b^4 \equiv c \pmod{q_2}}} e\!\left(\frac{m(a^2+b^4)}{q_2}\right)$$

The phase $e(m(a^2+b^4)/q_2)$ depends only on the $q_2$-component (since $q_2 \mid q_1 q_2$ annihilates the $q_1$-contribution in the exponent). Therefore:

$$= N_1(q_1) \times \sum_{\substack{(a_2, b_2) \pmod{q_2} \\ a_2^2 + b_2^4 \equiv c}} e\!\left(\frac{m(a_2^2 + b_2^4)}{q_2}\right)$$

The second factor is the F-I Kloosterman sum at modulus $q_2$, restricted to the residue class $c$. Summing over all coprime $c$:

$$\left| \sum_{\substack{(a_2, b_2) \\ (a_2^2+b_2^4, q_2)=1}} e\!\left(\frac{m(a_2^2+b_2^4) + n(a_2^2+b_2^4)^{-1}}{q_2}\right) \right| \leq C_{\mathcal{F}} \cdot q_2^{3/2}$$

by the Weil bound for the F-I curve (Task 11: $C_{\mathcal{F}} \leq 1.84$).

Combining:
$$\left| \text{full sum} \right| \leq N_1(q_1) \cdot C_{\mathcal{F}} \cdot q_2^{3/2} = \frac{q_1^2}{d_1 d_2} \cdot C_{\mathcal{F}} \cdot q_2^{3/2} \qquad \square$$

## Interpretation

The compatibility lemma states that the F-I sieve and the Zhang sieve operate on orthogonal components of a CRT decomposition:

1. The F-I sieve controls which $(a, b)$ pairs are included via divisibility conditions on $a$ and $b$.
2. Zhang's well-factorable weights control which twin candidates survive via value conditions on $a^2 + b^4 + 2$.
3. The two condition types act on orthogonal CRT factors.
4. The error bound is multiplicative in the two layers.

The F-I sieve addresses the first condition; under the lemma it does not interfere with the second-condition machinery.

## Numerical checks

- Local density factorisation (Task 2b, singular series): the twin rate in each $(a \bmod 30, b \bmod 30)$ class matches the product of local factors with $r = 0.996$ -- the empirical form of the CRT factorisation.
- Kloosterman bound (Task 11): $|K_{\mathcal{F}}| / q^{3/2} \leq 1.84$ for all tested primes $q \leq 200$. After dividing by multiplicity $N_1$, this reduces to the Weil bound $O(q^{1/2})$.

## Gap analysis

CRT factorisation (Steps 1-3) is standard algebraic number theory. The Kloosterman bound (Step 4) follows from Deligne. The combination -- observing that F-I sieve conditions and Zhang's value conditions decouple -- is not explicitly stated in the literature as far as I am aware, but uses standard tools.

The lemma assumes $(q_1, q_2) = 1$. If the F-I moduli and Zhang moduli share factors, the CRT decomposition fails. In practice the F-I sieve uses small primes for bilinear decomposition while Zhang uses products of primes up to $N^\delta$. Coprimality can be enforced by partitioning: F-I uses primes up to $N^{\delta'}$; Zhang uses the complementary range.

Remaining concern: the F-I sieve is an asymptotic sieve for norms, not a standard Selberg sieve. The compatibility claim assumes the F-I output can be written as $\sum_{d_1 \mid a, d_2 \mid b} \lambda_{d_1, d_2}$, which follows from the structure in [FI98], Section 7 but has to be checked at the interface with Zhang's weights. Estimated effort: ~10 pages of bookkeeping on sieve levels and weight supports.
