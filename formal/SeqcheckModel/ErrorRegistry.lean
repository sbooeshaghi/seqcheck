set_option autoImplicit false

namespace SeqcheckModel

/-- Closed mechanical basis used to instantiate bounded error cases. -/
inductive PrimitiveOperator where
  | assignmentBindingInsertion
  | assignmentBindingDeletion
  | assignmentBindingSubstitution
  | declarationNodeInsertion
  | declarationNodeDeletion
  | declarationValueSubstitution
  | declarationChildPermutation
  | sequenceSubstitution
  | sequenceInsertion
  | sequenceDeletion
  | regionInsertion
  | regionDeletion
  | regionPermutation
  | regionOrientationFlip
  | projectionStrandSelection
  | projectionStartShift
  | projectionLengthChange
  | qualityScoreSubstitution
  | recordPairInsertion
  | recordPairDeletion
  | sourceSegmentReassignment
  | moleculeCopyNumberChange
  | datasetRecordInsertion
  | datasetRecordDeletion
  | relationLinkInsertion
  | relationLinkDeletion
  | relationLinkSubstitution
  deriving DecidableEq, Repr

def primitiveOperatorId : PrimitiveOperator → String
  | .assignmentBindingInsertion => "ERR:operator:assignment_binding_insertion"
  | .assignmentBindingDeletion => "ERR:operator:assignment_binding_deletion"
  | .assignmentBindingSubstitution => "ERR:operator:assignment_binding_substitution"
  | .declarationNodeInsertion => "ERR:operator:declaration_node_insertion"
  | .declarationNodeDeletion => "ERR:operator:declaration_node_deletion"
  | .declarationValueSubstitution => "ERR:operator:declaration_value_substitution"
  | .declarationChildPermutation => "ERR:operator:declaration_child_permutation"
  | .sequenceSubstitution => "ERR:operator:sequence_substitution"
  | .sequenceInsertion => "ERR:operator:sequence_insertion"
  | .sequenceDeletion => "ERR:operator:sequence_deletion"
  | .regionInsertion => "ERR:operator:region_insertion"
  | .regionDeletion => "ERR:operator:region_deletion"
  | .regionPermutation => "ERR:operator:region_permutation"
  | .regionOrientationFlip => "ERR:operator:region_orientation_flip"
  | .projectionStrandSelection => "ERR:operator:projection_strand_selection"
  | .projectionStartShift => "ERR:operator:projection_start_shift"
  | .projectionLengthChange => "ERR:operator:projection_length_change"
  | .qualityScoreSubstitution => "ERR:operator:quality_score_substitution"
  | .recordPairInsertion => "ERR:operator:record_pair_insertion"
  | .recordPairDeletion => "ERR:operator:record_pair_deletion"
  | .sourceSegmentReassignment => "ERR:operator:source_segment_reassignment"
  | .moleculeCopyNumberChange => "ERR:operator:molecule_copy_number_change"
  | .datasetRecordInsertion => "ERR:operator:dataset_record_insertion"
  | .datasetRecordDeletion => "ERR:operator:dataset_record_deletion"
  | .relationLinkInsertion => "ERR:operator:relation_link_insertion"
  | .relationLinkDeletion => "ERR:operator:relation_link_deletion"
  | .relationLinkSubstitution => "ERR:operator:relation_link_substitution"

def allPrimitiveOperators : List PrimitiveOperator :=
  [
    .assignmentBindingInsertion,
    .assignmentBindingDeletion,
    .assignmentBindingSubstitution,
    .declarationNodeInsertion,
    .declarationNodeDeletion,
    .declarationValueSubstitution,
    .declarationChildPermutation,
    .sequenceSubstitution,
    .sequenceInsertion,
    .sequenceDeletion,
    .regionInsertion,
    .regionDeletion,
    .regionPermutation,
    .regionOrientationFlip,
    .projectionStrandSelection,
    .projectionStartShift,
    .projectionLengthChange,
    .qualityScoreSubstitution,
    .recordPairInsertion,
    .recordPairDeletion,
    .sourceSegmentReassignment,
    .moleculeCopyNumberChange,
    .datasetRecordInsertion,
    .datasetRecordDeletion,
    .relationLinkInsertion,
    .relationLinkDeletion,
    .relationLinkSubstitution
  ]

theorem allPrimitiveOperators_complete (operator : PrimitiveOperator) :
    operator ∈ allPrimitiveOperators := by
  cases operator <;> simp [allPrimitiveOperators]

theorem primitiveOperatorIds_unique :
    (allPrimitiveOperators.map primitiveOperatorId).Nodup := by
  decide

/-- Common mechanical operations defined as restrictions or compositions of the basis. -/
inductive DerivedOperator where
  | sequenceReplacement
  | sequenceReversal
  | sequenceReverseComplement
  | fixedLengthInsertion
  | regionReplacement
  | regionDuplication
  | projectionAnchorSelection
  | chimera
  | foreignSourceRead
  | readTruncation
  | orientationReversal
  | oppositeStrandPriming
  | fileSwap
  | datasetRecordReplacement
  | datasetRecordDuplication
  | diversityCollapse
  | relationReassignment
  deriving DecidableEq, Repr

def derivedOperatorId : DerivedOperator → String
  | .sequenceReplacement => "ERR:operator:sequence_replacement"
  | .sequenceReversal => "ERR:operator:sequence_reversal"
  | .sequenceReverseComplement => "ERR:operator:sequence_reverse_complement"
  | .fixedLengthInsertion => "ERR:operator:fixed_length_insertion"
  | .regionReplacement => "ERR:operator:region_replacement"
  | .regionDuplication => "ERR:operator:region_duplication"
  | .projectionAnchorSelection => "ERR:operator:projection_anchor_selection"
  | .chimera => "ERR:operator:chimera"
  | .foreignSourceRead => "ERR:operator:foreign_source_read"
  | .readTruncation => "ERR:operator:read_truncation"
  | .orientationReversal => "ERR:operator:orientation_reversal"
  | .oppositeStrandPriming => "ERR:operator:opposite_strand_priming"
  | .fileSwap => "ERR:operator:file_swap"
  | .datasetRecordReplacement => "ERR:operator:dataset_record_replacement"
  | .datasetRecordDuplication => "ERR:operator:dataset_record_duplication"
  | .diversityCollapse => "ERR:operator:diversity_collapse"
  | .relationReassignment => "ERR:operator:relation_reassignment"

def allDerivedOperators : List DerivedOperator :=
  [
    .sequenceReplacement,
    .sequenceReversal,
    .sequenceReverseComplement,
    .fixedLengthInsertion,
    .regionReplacement,
    .regionDuplication,
    .projectionAnchorSelection,
    .readTruncation,
    .orientationReversal,
    .oppositeStrandPriming,
    .chimera,
    .foreignSourceRead,
    .fileSwap,
    .datasetRecordReplacement,
    .datasetRecordDuplication,
    .diversityCollapse,
    .relationReassignment
  ]

theorem allDerivedOperators_complete (operator : DerivedOperator) :
    operator ∈ allDerivedOperators := by
  cases operator <;> simp [allDerivedOperators]

theorem derivedOperatorIds_unique :
    (allDerivedOperators.map derivedOperatorId).Nodup := by
  decide

end SeqcheckModel
