import SeqcheckModel

set_option autoImplicit false

open SeqcheckModel

def renderBase : Base → Char
  | .A => 'A'
  | .C => 'C'
  | .G => 'G'
  | .T => 'T'
  | .N => 'N'

def renderSequence (sequence : List Base) : String :=
  String.ofList (sequence.map renderBase)

def exampleMolecule : List Base :=
  [.A, .C, .G, .T, .A, .A, .C, .G, .T, .T]

def examplePrimer : Primer := { start := 4, stop := 6 }

def exampleRegions : Molecule :=
  [
    {
      id := "barcode"
      orientation := .forward
      constraint := .onlist [[.A, .C, .G]]
      sequence := [.A, .C, .G]
    },
    {
      id := "linker"
      orientation := .forward
      constraint := .fixed [.T, .T]
      sequence := [.T, .T]
    }
  ]

def main : IO Unit := do
  IO.println s!"primer_strand_choices\t{(primerStrandChoices [examplePrimer]).length}"
  IO.println s!"linearized_regions\t{renderSequence (linearize exampleRegions)}"
  IO.println s!"reverse_complement\t{renderSequence (reverseComplement [.A, .C, .G, .T, .N])}"
  IO.println s!"positive_projection\t{renderSequence (positiveProjection examplePrimer 4 exampleMolecule)}"
  IO.println s!"negative_projection\t{renderSequence (negativeProjection examplePrimer 4 exampleMolecule)}"
  IO.println s!"inserted_region_start\t{regionStart (insertLength [5, 3, 7] 1 2) 3}"
  IO.println s!"deleted_region_start\t{regionStart (removeRegion [5] [7]) 1}"
  IO.println s!"duplicated_region_start\t{regionStart (duplicateRegion [5] 3 [7]) 3}"
  IO.println s!"permuted_total_length\t{([7, 5, 3] : List Nat).sum}"
  IO.println s!"insert_bases\t{renderSequence (insertBases [.A, .C, .G] 1 [.T, .T])}"
  IO.println s!"delete_bases\t{renderSequence (deleteBases [.A, .C, .G, .T] 1 2)}"
  IO.println s!"chimera\t{renderSequence (chimera [.A, .C, .G] [.T, .T, .A] 2 1)}"
  IO.println s!"fixed_length_insert\t{(fixedLengthInsert [1, 2] [9, 9] [3, 4, 5, 6])}"
  IO.println s!"removed_suffix_bases\t{4 - ([3, 4, 5, 6].take (4 - 2)).length}"
  IO.println s!"altered_failure_count\t{mixtureTotal 100 20 0 1}"
