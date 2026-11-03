set_option autoImplicit false

namespace SeqcheckModel

abbrev MoleculeId := String
abbrev RecordId := String

/-- Source identity for one half-open interval of an observed FASTQ record. -/
structure SourceSegment where
  start : Nat
  stop : Nat
  moleculeId : MoleculeId
  deriving DecidableEq, Repr

/-- A record can contain one source segment or several segments in a chimera. -/
structure ReadSource where
  recordId : RecordId
  segments : List SourceSegment
  deriving DecidableEq, Repr

/-- Realized multiplicity of source molecules before records are sampled. -/
abbrev MoleculeCopyNumbers := List (MoleculeId × Nat)

end SeqcheckModel
