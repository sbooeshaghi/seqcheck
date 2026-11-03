set_option autoImplicit false

namespace SeqcheckModel

/-- Two generating errors are equivalent when this experiment emits the same read. -/
def ObservationallyEquivalent {E M R : Type} (observe : E → M → R)
    (molecule : M) (left right : E) : Prop :=
  observe left molecule = observe right molecule

theorem observationallyEquivalent_reflexive {E M R : Type} (observe : E → M → R)
    (molecule : M) (error : E) :
    ObservationallyEquivalent observe molecule error error := by
  rfl

theorem observationallyEquivalent_symmetric {E M R : Type} (observe : E → M → R)
    (molecule : M) {left right : E}
    (h : ObservationallyEquivalent observe molecule left right) :
    ObservationallyEquivalent observe molecule right left := by
  exact h.symm

theorem observationallyEquivalent_transitive {E M R : Type} (observe : E → M → R)
    (molecule : M) {first second third : E}
    (h₁ : ObservationallyEquivalent observe molecule first second)
    (h₂ : ObservationallyEquivalent observe molecule second third) :
    ObservationallyEquivalent observe molecule first third := by
  exact h₁.trans h₂

/-- Total additive score for `sampleSize - alteredCount` baseline reads and
`alteredCount` changed reads. Integer scores avoid rounding assumptions. -/
def mixtureTotal (sampleSize alteredCount : Nat)
    (baselineScore alteredScore : Int) : Int :=
  (↑(sampleSize - alteredCount) : Int) * baselineScore +
    (↑alteredCount : Int) * alteredScore

/-- The change in an additive QC total is the altered count times the per-read change. -/
theorem additive_mixture_response (sampleSize alteredCount : Nat)
    (baselineScore alteredScore : Int) (hcount : alteredCount ≤ sampleSize) :
    mixtureTotal sampleSize alteredCount baselineScore alteredScore -
        (↑sampleSize : Int) * baselineScore =
      (↑alteredCount : Int) * (alteredScore - baselineScore) := by
  unfold mixtureTotal
  rw [Int.ofNat_sub hcount, Int.sub_mul, Int.mul_sub]
  omega

/-- A pass-to-fail perturbation increases the failed-read count by exactly `k`. -/
theorem passToFail_increases_failures (sampleSize alteredCount : Nat)
    (_hcount : alteredCount ≤ sampleSize) :
    mixtureTotal sampleSize alteredCount 0 1 = (↑alteredCount : Int) := by
  simp [mixtureTotal]

end SeqcheckModel
