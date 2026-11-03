set_option autoImplicit false

namespace SeqcheckModel

/-- Canonical DNA bases plus `N`, which may occur in an observed read. -/
inductive Base where
  | A
  | C
  | G
  | T
  | N
  deriving DecidableEq, Repr

/-- Watson-Crick complement, with `N` left unresolved. -/
def complement : Base → Base
  | .A => .T
  | .T => .A
  | .C => .G
  | .G => .C
  | .N => .N

@[simp] theorem complement_involutive (base : Base) :
    complement (complement base) = base := by
  cases base <;> rfl

/-- Reverse complement of a called DNA sequence. -/
def reverseComplement (sequence : List Base) : List Base :=
  (sequence.map complement).reverse

@[simp] theorem reverseComplement_involutive (sequence : List Base) :
    reverseComplement (reverseComplement sequence) = sequence := by
  simp [reverseComplement, List.map_reverse, List.map_map, Function.comp_def]

@[simp] theorem reverseComplement_length (sequence : List Base) :
    (reverseComplement sequence).length = sequence.length := by
  simp [reverseComplement]

end SeqcheckModel
