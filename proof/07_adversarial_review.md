# Adversarial Review

## Claim under scrutiny

FI98 (asymptotic for $\Lambda(n)$ restricted to $n = a^2 + b^4$) combined with Polymath 8a ($\theta > 1/2$ at smooth moduli) and a compatibility lemma yields infinitely many F-I twin primes.

## Attack 1: the "automatic coprimality" claim

The earlier write-up asserted that divisors of $n$ and divisors of $n+2$ are automatically coprime, since $n+2 - n = 2$ and both are odd.

This is correct for divisors of $n$ versus divisors of $n+2$. However, the F-I sieve does not use divisors of $n = a^2 + b^4$; it uses divisors of $a$ and $b$ separately ($d_1 \mid a$, $d_2 \mid b$). These are not divisors of $n$.

For the full argument the F-I sieve moduli and the Polymath moduli must be coprime. This requires a prime-splitting argument -- partitioning small primes between the two sieves -- not the shift argument.

Severity: moderate. Prime splitting is a standard technique with negligible efficiency loss. The proof documents (03, 05) overclaimed by labelling coprimality "automatic." Fix: amend proof/05 to use prime splitting for the F-I sieve parameters.

## Attack 2: the two-layer architecture for twins specifically

The earlier claim: Layer 1 (F-I) handles $\Lambda(n)$, Layer 2 (Polymath) handles $\Lambda(n+2)$; since each layer breaks parity independently, the product $\Lambda(n)\Lambda(n+2)$ has a positive main term dominating the error.

Polymath 8a gives BV at level $\theta > 1/2$, but only for smooth moduli. This is used in the Maynard-Tao framework, which requires $M_k > 4/\theta$.

For twins ($k=2$, tuple $\{0,2\}$):
- $M_2 \approx 4.98$
- Threshold: $M_2 > 4/\theta = 4/0.523 \approx 7.65$
- $4.98 < 7.65$: condition not met

Even with BV $> 1/2$, the Maynard-Tao method does not give twins; it gives bounded gaps (using $k \geq 3$, where $M_k$ exceeds the threshold).

The earlier proposal was that since the F-I sieve already detects $\Lambda(n)$, only one further prime ($n+2$) remains to be detected, and the Selberg sieve with BV at level $> 1/2$ should suffice for a single prime condition.

The Selberg sieve with BV at level $> 1/2$ gives:
- an upper bound for the count of primes in a shifted sequence -- always available;
- a lower bound -- requires Bombieri's asymptotic sieve, which needs BV at all moduli, not just smooth ones.

Polymath 8a gives BV $> 1/2$ at smooth moduli only. The asymptotic sieve needs BV at all moduli (Elliott-Halberstam).

Consequence: BV $> 1/2$ at smooth moduli gives bounded gaps via Maynard-Tao with large $k$, but does not give an asymptotic for the twin prime count, which would need BV at all moduli.

Verdict: the two-layer architecture as stated does not yield Result B. The smooth-moduli restriction is a substantive limitation.

Result A is unaffected: it uses Maynard-Tao with $k=3$ and $M_3 > 8$, which is sufficient with BV at level $1/2$.

## Attack 3: does the F-I sieve output match Definition 2.5?

Claim: the F-I sieve produces a coefficient sequence with the Siegel-Walfisz property (Definition 2.5(ii) of Polymath 8a).

The F-I sieve output is not a standard coefficient sequence; it is the output of the asymptotic sieve for norms, with algebraic structure from $\mathbb{Z}[i]$. The output is

    alpha_FI(n) ~ Lambda(n) * (F-I correction)

For the Siegel-Walfisz property we require

    |Delta(alpha_FI * 1_{(.,r)=1}; a(q))| << tau(qr)^{O(1)} * N * log^{-A} x

for all $q, r$. Numerical verification (proof/06) shows exponential decay with $c \in [1.7, 3.7]$, stronger than polynomial.

Caveat: the numerical check was at $N = 10^8$ for $q \leq 31$. Siegel-Walfisz requires the bound at all fixed $q$ as $N \to \infty$. The F-I sieve has BV range up to $N^{3/8}$; for $q > N^{3/8}$ the estimate may break down, but this is outside the Siegel-Walfisz regime.

Verdict: minor. Siegel-Walfisz concerns fixed $q$ as $N \to \infty$; for any fixed $q$ the F-I asymptotic formula gives the required bound.

## Attack 4: Type III estimate adaptation

Claim: the Polymath 8a Type III estimate (Theorem 2.8(v)) adapts to the F-I setting.

The Type III estimate involves trilinear sums with three smooth coefficient sequences. One of the sequences here is the F-I sieve output, which is not smooth in the Vaughan sense.

The Type III estimate is the deepest part of the Polymath proof, relying on bounds for hyper-Kloosterman sums via Deligne. Adapting it to F-I would require verifying that the exponential sums arising from the F-I parametrization satisfy analogous bounds.

Verdict: substantive concern for the strongest version ($\theta = 1/2 + 7/300$). The weaker version (Theorem 2.4(ii), Weil bounds only, $\theta \approx 0.512$) avoids the Type III issue; this suffices for Result A.

## Attack 5: prior art

Applying bounded-gaps machinery to a subsequence of primes is a natural idea. The F-I result is from 1998 and Maynard-Tao from 2013. Possible reasons nobody has published this combination:

1. It is folklore -- known but not separately written up.
2. There is a known obstruction missed here.
3. It has been considered "only" bounded gaps in a special set and not pursued.
4. It has been overlooked.

Verdict: needs literature check. Search MathOverflow and the Polymath wiki for "bounded gaps Friedlander Iwaniec" or "prime gaps polynomial form" before any circulation.

## Summary

| Attack | Severity | Effect on Result A | Effect on Result B |
|--------|----------|-------------------|-------------------|
| Coprimality overclaim | Moderate | None (fixable) | None (fixable) |
| Two-layer for twins | Blocking | None | Blocks Result B |
| Coefficient sequence | Minor | None | N/A |
| Type III adaptation | Substantive | Minor (weaker version suffices) | N/A |
| Prior art check | Unknown | Unknown | Unknown |

## Revised status

Result A (bounded gaps $\leq 6$ near F-I values): likely correct. Uses only F-I BV at level $1/2$ plus Maynard-Tao with $M_3 > 8$. No BV $> 1/2$ needed; no smooth-moduli issues.

Result B (F-I twin primes): not established. The two-layer architecture does not close because:

1. Maynard-Tao at $k=2$ has $M_2 = 4.98 < 4/\theta$ for $\theta \leq 0.8$.
2. The asymptotic sieve requires BV at all moduli, not smooth moduli only.
3. A "one layer already done" argument does not bypass the $M_k$ threshold; the Maynard-Tao optimization is about detecting multiple primes simultaneously, not leveraging one already detected.

## What would be needed for Result B

1. Elliott-Halberstam for F-I primes -- BV at level $> 1/2$ for all moduli, not only smooth ones. Conjectured; unproven.
2. A different mechanism for the second condition. The identity $2 = -i(1+i)^2$ in $\mathbb{Z}[i]$ gives algebraic structure for the shift, but this has not been developed into a parity-breaking device.
3. Higher-dimensional Maynard-Tao, e.g. tuple $\{0, 2, 6\}$ with $k=3$ and $M_3 > 8$. This gives "at least 2 of 3 prime," which may include $(0, 2)$ but does not force it.

## Attack 6: Result A statement is weaker than claimed

Original claim: "bounded gaps $\leq 6$ among F-I primes."

Maynard-Tao with tuple $\{0, 2, 6\}$ applied to the F-I subsequence gives: infinitely many $n = a^2 + b^4$ with at least 2 of $\{n, n+2, n+6\}$ prime. The method does not specify which two. Cases:

- $n$ and $n+2$ (gap 2, $n$ is F-I prime);
- $n$ and $n+6$ (gap 6, $n$ is F-I prime);
- $n+2$ and $n+6$ (gap 4, neither is F-I).

In the third case we have a prime gap $\leq 6$ near an F-I value, but neither prime is itself F-I.

Forcing $n$ to be one of the primes would require either (a) using the F-I sieve separately to force $\Lambda(n) > 0$ -- the two-layer route, which hits the $M_2 < 8$ wall -- or (b) choosing $k$ large enough to guarantee $3+$ primes in the tuple (which does not force $n$ prime either).

Verdict: moderate. The correct statement is "infinitely many prime pairs with gap $\leq 6$, each within distance 6 of an F-I value," not "bounded gaps among F-I primes."

## Attack 7: prior art

No published paper applies Maynard-Tao to F-I primes specifically. Related items:

- A September 2025 preprint ("On a Conditional Approach to the Twin Prime Conjecture") shows twin primes follow from Elliott-Halberstam. Consistent with the status of Result B here.
- Maynard (2015) generalised F-I to incomplete norm forms but did not combine with bounded gaps.
- The Polymath wiki does not list F-I primes as a test case.

Verdict: uncertain. Either the Result A combination has been overlooked, or a known obstruction (perhaps in the BV derivation) makes it uninteresting to specialists.

## Flaw list

| # | Flaw | Severity | Affects |
|---|------|----------|---------|
| 1 | Two-layer does not give twins (needs EH, not smooth BV) | Blocking | Result B |
| 2 | Coprimality overclaim (need prime splitting for $a, b$ divisors) | Moderate | Both (fixable) |
| 3 | Result A statement weaker than claimed (primes near F-I, not F-I primes) | Moderate | Result A |
| 4 | Prior art unknown | Uncertain | Both |
| 5 | Type III adaptation for strongest $\theta$ | Minor | Result A (avoidable) |
| 6 | Coefficient sequence structure match | Minor | Both |
| 7 | Numerical verification scope | Minor | Neither |

## Conclusion

- Bounded gaps near F-I values (Result A): argument appears valid and modest.
- Twin primes on the F-I curve (Result B): not established by the two-layer construction.

The obstruction is the standard one. Pushing $\theta$ past $1/2$ at smooth moduli gives bounded gaps through Maynard-Tao, not a specific small gap through the asymptotic sieve (which would require BV at all moduli). The F-I sieve addresses the first condition; the second remains outside its reach.
