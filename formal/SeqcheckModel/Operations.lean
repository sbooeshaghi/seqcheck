import SeqcheckModel.Alphabet

set_option autoImplicit false

namespace SeqcheckModel

/-- An observed FASTQ record. Sequence and quality always have equal length. -/
structure FastqRecord where
  sequence : List Base
  quality : List Nat
  lengthsEqual : sequence.length = quality.length
  deriving Repr

/-- Replace one called base. An out-of-range position leaves the read unchanged. -/
def substituteBase (sequence : List Base) (position : Nat) (replacement : Base) :
    List Base :=
  sequence.set position replacement

/-- Insert a sequence before a called-base position. -/
def insertBases (sequence : List Base) (position : Nat) (inserted : List Base) :
    List Base :=
  sequence.take position ++ inserted ++ sequence.drop position

/-- Delete `count` called bases beginning at `position`. -/
def deleteBases (sequence : List Base) (position count : Nat) : List Base :=
  sequence.take position ++ sequence.drop (position + count)

def insertValues {α : Type} (values : List α) (position : Nat)
    (inserted : List α) : List α :=
  values.take position ++ inserted ++ values.drop position

def deleteValues {α : Type} (values : List α) (position count : Nat) : List α :=
  values.take position ++ values.drop (position + count)

theorem insertBases_atBoundary (before inserted after : List Base) :
    insertBases (before ++ after) before.length inserted =
      before ++ inserted ++ after := by
  simp [insertBases, List.append_assoc]

theorem deleteBases_middle (before middle after : List Base) :
    deleteBases (before ++ middle ++ after) before.length middle.length =
      before ++ after := by
  simp [deleteBases, List.append_assoc]

/-- Insert paired calls and scores while retaining the FASTQ length invariant. -/
def insertBaseQualityPairs (record : FastqRecord) (position : Nat)
    (bases : List Base) (scores : List Nat)
    (hpairs : bases.length = scores.length) : FastqRecord :=
  {
    sequence := insertBases record.sequence position bases
    quality := insertValues record.quality position scores
    lengthsEqual := by
      simp [insertBases, insertValues, record.lengthsEqual, hpairs]
  }

/-- Delete the same interval from calls and scores. -/
def deleteBaseQualityPairs (record : FastqRecord) (position count : Nat) :
    FastqRecord :=
  {
    sequence := deleteBases record.sequence position count
    quality := deleteValues record.quality position count
    lengthsEqual := by
      simp [deleteBases, deleteValues, record.lengthsEqual]
  }

theorem insertBaseQualityPairs_valid (record : FastqRecord) (position : Nat)
    (bases : List Base) (scores : List Nat)
    (hpairs : bases.length = scores.length) :
    (insertBaseQualityPairs record position bases scores hpairs).sequence.length =
      (insertBaseQualityPairs record position bases scores hpairs).quality.length := by
  exact (insertBaseQualityPairs record position bases scores hpairs).lengthsEqual

theorem deleteBaseQualityPairs_valid (record : FastqRecord) (position count : Nat) :
    (deleteBaseQualityPairs record position count).sequence.length =
      (deleteBaseQualityPairs record position count).quality.length := by
  exact (deleteBaseQualityPairs record position count).lengthsEqual

def truncateRead (sequence : List Base) (length : Nat) : List Base :=
  sequence.take length

def reverseReadOrientation (sequence : List Base) : List Base :=
  reverseComplement sequence

def replaceRead (_sequence replacement : List Base) : List Base :=
  replacement

/-- Join a left prefix to a right suffix. -/
def chimera (left right : List Base) (leftLength rightStart : Nat) : List Base :=
  left.take leftLength ++ right.drop rightStart

@[simp] theorem substituteBase_preserves_length (sequence : List Base)
    (position : Nat) (replacement : Base) :
    (substituteBase sequence position replacement).length = sequence.length := by
  simp [substituteBase]

@[simp] theorem insertBases_length (sequence inserted : List Base) (position : Nat) :
    (insertBases sequence position inserted).length =
      sequence.length + inserted.length := by
  simp [insertBases, List.length_take, List.length_drop]
  omega

@[simp] theorem insertValues_length {α : Type} (values inserted : List α)
    (position : Nat) :
    (insertValues values position inserted).length =
      values.length + inserted.length := by
  simp [insertValues, List.length_take, List.length_drop]
  omega

@[simp] theorem deleteValues_length {α : Type} (values : List α)
    (position count : Nat) (hwithin : position + count ≤ values.length) :
    (deleteValues values position count).length = values.length - count := by
  simp [deleteValues, List.length_take, List.length_drop]
  omega

@[simp] theorem deleteBases_length (sequence : List Base) (position count : Nat)
    (hwithin : position + count ≤ sequence.length) :
    (deleteBases sequence position count).length = sequence.length - count := by
  simp [deleteBases, List.length_take, List.length_drop]
  omega

@[simp] theorem truncateRead_length (sequence : List Base) (length : Nat) :
    (truncateRead sequence length).length = min length sequence.length := by
  simp [truncateRead]

@[simp] theorem reverseReadOrientation_involutive (sequence : List Base) :
    reverseReadOrientation (reverseReadOrientation sequence) = sequence := by
  simp [reverseReadOrientation]

@[simp] theorem replaceRead_eq (sequence replacement : List Base) :
    replaceRead sequence replacement = replacement := by
  rfl

@[simp] theorem chimera_length (left right : List Base)
    (leftLength rightStart : Nat) :
    (chimera left right leftLength rightStart).length =
      min leftLength left.length + (right.length - rightStart) := by
  simp [chimera, List.length_take, List.length_drop]

end SeqcheckModel
