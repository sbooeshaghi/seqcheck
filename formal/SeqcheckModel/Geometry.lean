import SeqcheckModel.Alphabet

set_option autoImplicit false

namespace SeqcheckModel

inductive Strand where
  | positive
  | negative
  deriving DecidableEq, Repr

def Strand.flip : Strand → Strand
  | .positive => .negative
  | .negative => .positive

@[simp] theorem Strand.flip_involutive (strand : Strand) :
    strand.flip.flip = strand := by
  cases strand <;> rfl

/-- A primer occupies the half-open molecule interval `[start, stop)`. -/
structure Primer where
  start : Nat
  stop : Nat
  deriving DecidableEq, Repr

/-- A primer and direction are declared assay metadata, not realized geometry. -/
structure PrimerChoice where
  primer : Primer
  strand : Strand
  deriving DecidableEq, Repr

/-- Realized geometry is the molecule window plus its emitted orientation. -/
structure ReadGeometry where
  start : Nat
  strand : Strand
  length : Nat
  deriving DecidableEq, Repr

/-- Both possible sequencing directions for every declared primer. -/
def primerStrandChoices : List Primer → List PrimerChoice
  | [] => []
  | primer :: primers =>
      { primer, strand := .positive } ::
      { primer, strand := .negative } :: primerStrandChoices primers

@[simp] theorem primerStrandChoices_length (primers : List Primer) :
    (primerStrandChoices primers).length = 2 * primers.length := by
  induction primers with
  | nil => rfl
  | cons primer primers ih =>
      simp [primerStrandChoices, ih, Nat.mul_add]

/-- A zero-based, half-open sequence window. -/
def slice (sequence : List Base) (start length : Nat) : List Base :=
  (sequence.drop start).take length

def project (geometry : ReadGeometry) (template : List Base) : List Base :=
  let window := slice template geometry.start geometry.length
  match geometry.strand with
  | .positive => window
  | .negative => reverseComplement window

/-- Geometry implied by one primer choice and a fixed cycle count. -/
def geometryFromPrimer (primer : Primer) (strand : Strand)
    (readLength : Nat) : ReadGeometry :=
  match strand with
  | .positive => { start := primer.stop, strand, length := readLength }
  | .negative => { start := primer.start - readLength, strand, length := readLength }

def flipReadWindow (geometry : ReadGeometry) : ReadGeometry :=
  { geometry with strand := geometry.strand.flip }

/-- Flipping one fixed molecule window reverse-complements its FASTQ string. -/
@[simp] theorem project_flipReadWindow (geometry : ReadGeometry)
    (template : List Base) :
    project (flipReadWindow geometry) template =
      reverseComplement (project geometry template) := by
  cases h : geometry.strand <;>
    simp [project, flipReadWindow, Strand.flip, h]

/-- Positive projection starts after the primer and moves right. -/
def positiveProjection (primer : Primer) (readLength : Nat)
    (template : List Base) : List Base :=
  project (geometryFromPrimer primer .positive readLength) template

/-- Negative projection starts before the same primer and moves left. -/
def negativeProjection (primer : Primer) (readLength : Nat)
    (template : List Base) : List Base :=
  project (geometryFromPrimer primer .negative readLength) template

@[simp] theorem positiveProjection_length (primer : Primer) (readLength : Nat)
    (template : List Base) (hread : readLength ≤ template.length - primer.stop) :
    (positiveProjection primer readLength template).length = readLength := by
  simp [positiveProjection, project, geometryFromPrimer, slice,
    List.length_take, List.length_drop, Nat.min_eq_left hread]

@[simp] theorem negativeProjection_length (primer : Primer) (readLength : Nat)
    (template : List Base) (hread : readLength ≤ primer.start)
    (hstart : primer.start ≤ template.length) :
    (negativeProjection primer readLength template).length = readLength := by
  simp [negativeProjection, project, geometryFromPrimer, reverseComplement, slice,
    List.length_take, List.length_drop]
  omega

/-- Same-primer opposite-strand sequencing uses a different molecule window. -/
theorem samePrimer_windows (primer : Primer) (readLength : Nat) :
    (geometryFromPrimer primer .positive readLength).start = primer.stop ∧
      (geometryFromPrimer primer .negative readLength).start =
        primer.start - readLength := by
  simp [geometryFromPrimer]

/-- Reverse-complementing a negative read restores its molecule-oriented window. -/
@[simp] theorem negativeProjection_to_moleculeOrientation (primer : Primer)
    (readLength : Nat) (template : List Base) :
    reverseComplement (negativeProjection primer readLength template) =
      slice template (primer.start - readLength) readLength := by
  simp [negativeProjection, project, geometryFromPrimer]

/-- Offset from start coordinates measured in sequencing direction, not molecule x. -/
def constrainedOffset (declaredStart observedStart : Nat) : Int :=
  (declaredStart : Int) - (observedStart : Int)

/-- Moving the read start downstream by `delta` moves the motif upstream by `delta`. -/
theorem downstreamStartShift_offset (start delta : Nat) :
    constrainedOffset start (start + delta) = -(delta : Int) := by
  unfold constrainedOffset
  omega

/-- Moving the read start upstream by `delta` yields a positive motif offset. -/
theorem upstreamStartShift_offset (start delta : Nat) (h : delta ≤ start) :
    constrainedOffset start (start - delta) = (delta : Int) := by
  simp [constrainedOffset]
  omega

/-- Translate a molecule window while retaining its length and emitted strand. -/
def moleculeWindowShiftOffset (strand : Strand) (delta : Int) : Int :=
  match strand with
  | .positive => -delta
  | .negative => delta

def readDirectionShift (strand : Strand) (distance : Int) : Int :=
  match strand with
  | .positive => distance
  | .negative => -distance

theorem readDirectionShift_offset (strand : Strand) (distance : Int) :
    moleculeWindowShiftOffset strand (readDirectionShift strand distance) =
      -distance := by
  cases strand <;> simp [moleculeWindowShiftOffset, readDirectionShift]

/-- An edit before a primer moves that same physical primer, not its identity. -/
def translatePrimer (primer : Primer) (distance : Nat) : Primer :=
  { start := primer.start + distance, stop := primer.stop + distance }

theorem negativePrimerTranslation_movesWindow (primer : Primer)
    (distance readLength : Nat) (h : readLength ≤ primer.start) :
    (geometryFromPrimer (translatePrimer primer distance) .negative readLength).start =
      (geometryFromPrimer primer .negative readLength).start + distance := by
  simp [geometryFromPrimer, translatePrimer]
  omega

end SeqcheckModel
