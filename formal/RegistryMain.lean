import SeqcheckModel.ErrorRegistry

set_option autoImplicit false

open SeqcheckModel

def main : IO Unit := do
  for operator in allPrimitiveOperators do
    IO.println s!"primitive\t{primitiveOperatorId operator}"
  for operator in allDerivedOperators do
    IO.println s!"derived\t{derivedOperatorId operator}"
