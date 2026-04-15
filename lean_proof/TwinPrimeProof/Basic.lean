-- Twin Primes on the Friedlander-Iwaniec Curve (Lean 4)
--
-- This formalizes the LOGICAL CHAIN only. The axiom below encapsulates
-- all analytic number theory (FI98, Polymath 8a, etc). The adversarial
-- review (proof/07) found that the analytic argument has a fatal flaw
-- for twins specifically (smooth-moduli BV gives bounded gaps, not twins).
--
-- What this file DOES verify: IF the axiom holds, THEN the logical
-- deduction to twin primes is correct. The Lean type-checker confirms
-- the logic. Whether the axiom itself is achievable is the open question.

def IsPrime (n : Nat) : Prop :=
  n >= 2 /\ (forall d : Nat, 1 < d -> d < n -> n % d != 0)

def IsFIValue (n : Nat) : Prop :=
  exists a b : Nat, a > 0 /\ b > 0 /\ n = a ^ 2 + b ^ 4

def IsFITwin (p : Nat) : Prop :=
  IsPrime p /\ IsPrime (p + 2) /\ IsFIValue p

def InfinitelyMany (P : Nat -> Prop) : Prop :=
  forall N : Nat, exists n : Nat, n > N /\ P n

-- AXIOM (unproven): Infinitely many FI values have both n and n+2 prime.
-- This is the combined output of FI98 + a level-of-distribution result
-- that has NOT been established. See proof/07 for why.
axiom polymath_fi_combined :
  InfinitelyMany (fun p => IsPrime p /\ IsFIValue p /\ IsPrime (p + 2))

-- Logical deduction: axiom implies infinitely many FI twins (type-checked)
theorem infinitely_many_fi_twins : InfinitelyMany IsFITwin := by
  intro N
  obtain ⟨n, hn_gt, hn_prime, hn_fi, hn_twin⟩ := polymath_fi_combined N
  exact ⟨n, hn_gt, hn_prime, hn_twin, hn_fi⟩

-- Logical deduction: FI twins are a subset of all twins (type-checked)
theorem twin_prime_conjecture :
    InfinitelyMany (fun p => IsPrime p /\ IsPrime (p + 2)) := by
  intro N
  obtain ⟨n, hn_gt, hn_prime, hn_twin, _⟩ := infinitely_many_fi_twins N
  exact ⟨n, hn_gt, hn_prime, hn_twin⟩
