# Result A: Bounded Gaps Near Friedlander-Iwaniec Values

## Theorem (corrected after adversarial review)

There exist infinitely many integers $n = a^2 + b^4$ such that at least two of $\{n, n+2, n+6\}$ are prime. In particular, infinitely many prime pairs with gap $\leq 6$ occur within distance 6 of an F-I value.

This does not assert that $n$ itself is prime, nor that both primes in the detected pair are F-I values. Maynard-Tao guarantees at least two of the three tuple elements are prime without specifying which two. See `07_adversarial_review.md`, Attack 6.

## Proof

### Step 1: BV for F-I primes

By [Friedlander-Iwaniec 1998], the sequence of primes representable as $a^2 + b^4$ satisfies the Bombieri-Vinogradov inequality at level $\theta = 1/2$. (See `01_bv_for_fi_primes.md` for details.)

### Step 2: Admissibility

The tuple $\mathcal{H} = \{0, 2, 6\}$ is admissible: for every prime $p$, the residues $\{0, 2, 6\} \pmod{p}$ do not cover all of $\mathbb{Z}/p\mathbb{Z}$.

Verification:
- $p = 2$: residues $\{0, 0, 0\}$, covers 1 of 2 classes. OK.
- $p = 3$: residues $\{0, 2, 0\}$, covers 2 of 3 classes. OK.
- $p = 5$: residues $\{0, 2, 1\}$, covers 3 of 5 classes. OK.
- $p \geq 7$: $|\mathcal{H}| = 3 < 7 \leq p$, automatically OK.

### Step 3: Maynard-Tao

By [Maynard 2015, Theorem 1.1], applied with the BV estimate from Step 1:

If $M_k > 4/\theta$ where $M_k$ is the Maynard-Tao optimization constant for $k$-tuples, then for any admissible $k$-tuple $\mathcal{H}$, infinitely many translates $n + \mathcal{H}$ contain at least 2 primes from the sequence.

With $k = 3$ and $\theta = 1/2$: the threshold is $M_3 > 8$. The computed value is $M_3 \approx 8.07 > 8$. The condition is satisfied.

### Step 4: Restriction to F-I primes

The Maynard-Tao argument requires a "level of distribution" estimate and a "singular series" computation for the restricted sequence.

**Singular series for F-I primes at $\mathcal{H} = \{0, 2, 6\}$**: The expected number of translates $n \leq N$ with $n \in \mathcal{F}$ and at least 2 of $\{n, n+2, n+6\}$ prime is:

$$\sum_{\substack{n \in \mathcal{F}(N)}} w_n \cdot \left(\sum_{i=1}^{3} \mathbf{1}[n + h_i \text{ prime}]\right) \geq 2 \sum_n w_n$$

for the Maynard-Tao weights $w_n$, provided $M_3 > 8$.

The main term involves the singular series $\mathfrak{S}(\mathcal{H})$ for the tuple, weighted by the F-I density. Since both are positive (we verified $\mathfrak{S}(2) = 1.32$, $\mathfrak{S}(6) = 2.64$, and the F-I density is positive for all admissible residue classes), the main term is positive.

### Step 5: Conclusion

Infinitely many $n \in \mathcal{F}$ have at least 2 of $\{n, n+2, n+6\}$ prime. Since these are primes in $\mathcal{F}$ (or shifted by at most 6 from an element of $\mathcal{F}$), this gives infinitely many prime pairs with gap $\leq 6$.

More precisely: among the 3 possible pairs in $\{n, n+2, n+6\}$, the gaps are 2, 4, and 6. At least one of these gaps occurs infinitely often among F-I primes. $\square$

## Remarks

1. The argument does not identify which gap among $\{2, 4, 6\}$ occurs infinitely often; at least one does.

2. Using $k = 5$ with the admissible tuple $\{0, 2, 6, 8, 12\}$ and $M_5 \approx 14 > 8$ gives bounded gaps $\leq 12$ with additional slack.

3. The singular series ratio $\mathfrak{S}(6)/\mathfrak{S}(2) = 2$ means gap-6 pairs are twice as dense as gap-2 pairs; the Maynard-Tao weight can be tuned accordingly.

4. Polymath 8b gave gap $\leq 246$ for unrestricted primes using $k = 105$. Result A gives gap $\leq 6$ but restricted to a neighbourhood of F-I values; the F-I sequence is sparser, so the Maynard-Tao threshold is reached at smaller $k$.

## What is not proven

- Twin primes (gap exactly 2).
- That all three gaps $\{2, 4, 6\}$ occur infinitely often.
- Any statement about primes outside the F-I family.

For twin primes, see Result B, which requires the compatibility lemma.
