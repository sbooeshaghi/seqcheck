import SeqcheckModel.Alphabet
import SeqcheckModel.Molecule
import SeqcheckModel.Geometry
import SeqcheckModel.Operations
import SeqcheckModel.Edits
import SeqcheckModel.Metrics

set_option autoImplicit false

namespace SeqcheckModel.Examples

open SeqcheckModel

-- CCAAGCTTACGG with primer [10,12); insertion of T at molecule coordinate 7.
example : negativeProjection { start := 10, stop := 12 } 8
    [.C, .C, .A, .A, .G, .C, .T, .T, .A, .C, .G, .G] =
    [.G, .T, .A, .A, .G, .C, .T, .T] := by decide

example : negativeProjection { start := 11, stop := 13 } 8
    [.C, .C, .A, .A, .G, .C, .T, .T, .T, .A, .C, .G, .G] =
    [.G, .T, .A, .A, .A, .G, .C, .T] := by decide

def molecule : List Base :=
  [.A, .C, .G, .T, .A, .A, .C, .G, .T, .T]

def primer : Primer := { start := 4, stop := 6 }

def regions : Molecule :=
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

example : reverseComplement [.A, .C, .G, .T, .N] = [.N, .A, .C, .G, .T] := by
  decide

example : (primerStrandChoices [primer]).length = 2 := by
  decide

example : linearize regions = [.A, .C, .G, .T, .T] := by
  decide

example : positiveProjection primer 4 molecule = [.C, .G, .T, .T] := by
  decide

example : negativeProjection primer 4 molecule = [.A, .C, .G, .T] := by
  decide

example : regionStart [5, 3, 7] 2 = 8 := by
  decide

example : regionStart (insertLength [5, 3, 7] 1 2) 3 = 10 := by
  decide

example : insertBases [.A, .C, .G] 1 [.T, .T] = [.A, .T, .T, .C, .G] := by
  decide

example : deleteBases [.A, .C, .G, .T] 1 2 = [.A, .T] := by
  decide

example : chimera [.A, .C, .G] [.T, .T, .A] 2 1 = [.A, .C, .T, .A] := by
  decide

example : fixedLengthInsert [1, 2] [9, 9] [3, 4, 5, 6] = [1, 2, 9, 9, 3, 4] := by
  decide

example : mixtureTotal 100 20 0 1 = 20 := by
  decide

end SeqcheckModel.Examples
