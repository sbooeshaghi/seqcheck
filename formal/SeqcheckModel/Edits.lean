import SeqcheckModel.Molecule
import SeqcheckModel.Operations

set_option autoImplicit false

namespace SeqcheckModel

/-- Region lengths in molecule order. Region `i` starts at the sum before `i`. -/
abbrev RegionLengths := List Nat

def regionStart (lengths : RegionLengths) (i : Nat) : Nat :=
  (lengths.take i).sum

def insertLength (lengths : RegionLengths) (boundary insertedLength : Nat) :
    RegionLengths :=
  lengths.take boundary ++ insertedLength :: lengths.drop boundary

theorem regionStart_split (lengths : RegionLengths) {boundary i : Nat}
    (h : boundary ≤ i) :
    regionStart lengths i =
      regionStart lengths boundary +
        ((lengths.drop boundary).take (i - boundary)).sum := by
  unfold regionStart
  rw [show i = boundary + (i - boundary) by omega]
  rw [List.take_add, List.sum_append]
  simp [Nat.add_sub_cancel_left]

/-- Inserting `t` at a region boundary moves every downstream start by `t`. -/
theorem insertion_shifts_downstream (lengths : RegionLengths)
    {boundary i insertedLength : Nat} (hboundary : boundary ≤ lengths.length)
    (hdownstream : boundary ≤ i) :
    regionStart (insertLength lengths boundary insertedLength) (i + 1) =
      regionStart lengths i + insertedLength := by
  rw [regionStart_split lengths hdownstream]
  unfold regionStart insertLength
  rw [List.take_append]
  have hlength : (lengths.take boundary).length = boundary :=
    List.length_take_of_le hboundary
  have htake : (lengths.take boundary).take (i + 1) = lengths.take boundary :=
    List.take_of_length_le (by omega)
  rw [htake, hlength]
  have hsub : i + 1 - boundary = (i - boundary) + 1 := by omega
  rw [hsub, List.take_succ_cons, List.sum_append, List.sum_cons]
  omega

def removeRegion (before after : RegionLengths) : RegionLengths :=
  before ++ after

def withRegion (before : RegionLengths) (regionLength : Nat)
    (after : RegionLengths) : RegionLengths :=
  before ++ regionLength :: after

def duplicateRegion (before : RegionLengths) (regionLength : Nat)
    (after : RegionLengths) : RegionLengths :=
  before ++ regionLength :: regionLength :: after

/-- Removing a region moves each later region left by the removed length. -/
theorem deletion_shifts_downstream (before after : RegionLengths)
    (regionLength i : Nat) :
    regionStart (removeRegion before after) (before.length + i) + regionLength =
      regionStart (withRegion before regionLength after)
        (before.length + 1 + i) := by
  simp [regionStart, removeRegion, withRegion, List.take_add, List.sum_append]
  omega

/-- Duplicating a region moves each later region right by the copied length. -/
theorem duplication_shifts_downstream (before after : RegionLengths)
    (regionLength i : Nat) :
    regionStart (duplicateRegion before regionLength after)
        (before.length + 2 + i) =
      regionStart (withRegion before regionLength after)
        (before.length + 1 + i) + regionLength := by
  simp [regionStart, duplicateRegion, withRegion, List.take_add, List.sum_append]
  omega

/-- Reordering regions preserves total molecule length. -/
theorem permutation_preserves_totalLength {original reordered : RegionLengths}
    (hperm : original.Perm reordered) :
    reordered.sum = original.sum := by
  exact hperm.symm.sum_nat

/-- Insert bases and retain the original total read length. -/
def fixedLengthInsert {α : Type} (before inserted after : List α) : List α :=
  (before ++ (inserted ++ after)).take (before.length + after.length)

/-- A fixed-length insertion keeps only the prefix of the original suffix that fits. -/
theorem fixedLengthInsert_eq {α : Type} (before inserted after : List α)
    (hfits : inserted.length ≤ after.length) :
    fixedLengthInsert before inserted after =
      before ++ inserted ++ after.take (after.length - inserted.length) := by
  unfold fixedLengthInsert
  rw [List.take_append]
  rw [List.take_of_length_le (by omega)]
  simp only [Nat.add_sub_cancel_left]
  rw [List.take_append]
  rw [List.take_of_length_le hfits]
  simp [List.append_assoc]

theorem fixedLengthInsert_preserves_readLength {α : Type}
    (before inserted after : List α)
    (hfits : inserted.length ≤ after.length) :
    (fixedLengthInsert before inserted after).length =
      before.length + after.length := by
  rw [fixedLengthInsert_eq before inserted after hfits]
  simp
  omega

/-- Fixed-length clipping removes exactly the insertion length from the old suffix. -/
theorem fixedLengthInsert_removedSuffixLength {α : Type} (inserted after : List α)
    (hfits : inserted.length ≤ after.length) :
    after.length - (after.take (after.length - inserted.length)).length =
      inserted.length := by
  simp [List.length_take]
  omega

/-- Deleting one region is base deletion at the same linearized boundary. -/
theorem linearize_regionDeletion (before after : Molecule) (region : Region) :
    deleteBases (linearize (before ++ region :: after))
        (linearize before).length region.orientedSequence.length =
      linearize (before ++ after) := by
  simpa [linearize_partition, linearize, List.append_assoc] using
    deleteBases_middle (linearize before) region.orientedSequence (linearize after)

/-- Duplicating one region is insertion of its oriented sequence at its boundary. -/
theorem linearize_regionDuplication (before after : Molecule) (region : Region) :
    insertBases (linearize (before ++ region :: after))
        ((linearize before).length + region.orientedSequence.length)
        region.orientedSequence =
      linearize (before ++ region :: region :: after) := by
  simpa [linearize_partition, linearize, List.append_assoc] using
    insertBases_atBoundary
      (linearize before ++ region.orientedSequence)
      region.orientedSequence
      (linearize after)

end SeqcheckModel
