import SeqcheckModel.Alphabet

set_option autoImplicit false

namespace SeqcheckModel

/-- Orientation of a region relative to the displayed molecule strand. -/
inductive Orientation where
  | forward
  | reverseComplement
  deriving DecidableEq, Repr

def Orientation.flip : Orientation → Orientation
  | .forward => .reverseComplement
  | .reverseComplement => .forward

@[simp] theorem Orientation.flip_involutive (orientation : Orientation) :
    orientation.flip.flip = orientation := by
  cases orientation <;> rfl

/-- Concrete constraint classes used by the formal examples.

Real seqspec fixed and onlist constraints may also contain patterns or variable
lengths. Those cases are sets of allowed strings and are described in the prose
model rather than reduced to this finite representation. -/
inductive SequenceConstraint where
  | fixed (sequence : List Base)
  | onlist (sequences : List (List Base))
  | random (minLength maxLength : Nat)
  deriving DecidableEq, Repr

/-- One realized leaf in molecule order, with its declared sequence constraint. -/
structure Region where
  id : String
  orientation : Orientation
  constraint : SequenceConstraint
  sequence : List Base
  deriving DecidableEq, Repr

def Region.orientedSequence (region : Region) : List Base :=
  match region.orientation with
  | .forward => region.sequence
  | .reverseComplement => reverseComplement region.sequence

def Region.flip (region : Region) : Region :=
  { region with orientation := region.orientation.flip }

@[simp] theorem Region.orientedSequence_flip (region : Region) :
    region.flip.orientedSequence = reverseComplement region.orientedSequence := by
  cases h : region.orientation <;>
    simp [Region.flip, Region.orientedSequence, Orientation.flip, h]

/-- A realized molecule is an ordered word of realized leaf regions. -/
abbrev Molecule := List Region

def linearize (molecule : Molecule) : List Base :=
  molecule.flatMap Region.orientedSequence

def moleculeRegionLengths (molecule : Molecule) : List Nat :=
  molecule.map fun region => region.orientedSequence.length

/-- Sequence outside the declared molecule makes fixed-cycle read-through explicit. -/
structure SequencingTemplate where
  leftFlank : List Base
  molecule : Molecule
  rightFlank : List Base
  deriving DecidableEq, Repr

def SequencingTemplate.sequence (template : SequencingTemplate) : List Base :=
  template.leftFlank ++ linearize template.molecule ++ template.rightFlank

def SequencingTemplate.moleculeStart (template : SequencingTemplate) : Nat :=
  template.leftFlank.length

/-- The linear molecule length is the sum of its realized region lengths. -/
theorem linearize_length (molecule : Molecule) :
    (linearize molecule).length = (moleculeRegionLengths molecule).sum := by
  simp [linearize, moleculeRegionLengths, List.length_flatMap]

/-- Linearization retains region order and removes only region boundaries. -/
theorem linearize_partition (before after : Molecule) (region : Region) :
    linearize (before ++ region :: after) =
      linearize before ++ region.orientedSequence ++ linearize after := by
  simp [linearize, List.append_assoc]

end SeqcheckModel
