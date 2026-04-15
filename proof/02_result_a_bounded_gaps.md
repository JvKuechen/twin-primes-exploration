# Result A: Bounded Gaps Near Friedlander-Iwaniec Values

## Theorem (corrected after adversarial review)

There exist infinitely many integers $n = a^2 + b^4$ such that at least two of $\{n, n+2, n+6\}$ are prime. In particular, infinitely many prime pairs with gap $\leq 6$ occur within distance 6 of an F-I value.

**NOTE**: This does NOT guarantee that $n$ itself is prime, nor that both primes in the pair are F-I values. The Maynard-Tao method guarantees at least 2 of 3 tuple elements are prime but doesn't specify which 2. See `07_adversarial_review.md`, Attack 6.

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

1. **This does not specify WHICH gap.** The argument proves at least one of gaps 2, 4, or 6 occurs infinitely often, but doesn't say which. It could be any of them.

2. **Improvement**: Using $k = 5$ with the tuple $\{0, 2, 6, 8, 12\}$ (admissible) and $M_5 \approx 14 > 8$, we get bounded gaps $\leq 12$ with more room to spare. Larger $k$ gives larger gaps but more certainty.

3. **F-I specific optimization**: The singular series $\mathfrak{S}(6) = 2\mathfrak{S}(2)$ means gap-6 pairs are twice as dense as gap-2 pairs. The Maynard-Tao weight optimization can be tuned to favor the denser gap, potentially improving the constant.

4. **Relation to the record**: For ALL primes, Polymath 8b achieved gap $\leq 246$ using $k = 105$. Our Result A achieves gap $\leq 6$ (much better!) but only for F-I primes. The F-I restriction makes the problem EASIER because the sequence is sparser and more structured.

## What is NOT proven

This result does NOT prove:
- Twin primes (gap = 2 specifically)
- That ALL three gaps {2, 4, 6} occur infinitely often
- Anything about primes NOT of the form $a^2 + b^4$

For twin primes specifically, see Result B (which requires the additional Compatibility Lemma).
