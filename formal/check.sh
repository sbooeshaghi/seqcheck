#!/bin/sh
set -eu

cd "$(dirname "$0")"
lake build
lake exe seqcheck-model-vectors > .lake/test-vectors.tsv
diff -u test-vectors.tsv .lake/test-vectors.tsv
lake exe seqcheck-error-operators > .lake/error-operator-ids.tsv
python3 - ../registry/mechanical_errors.json .lake/error-operator-ids.tsv <<'PY'
import json
import sys
from pathlib import Path

registry_path, lean_path = map(Path, sys.argv[1:])
registry = json.loads(registry_path.read_text())
expected = [
    f"{operator['kind']}\t{operator['id']}"
    for operator in registry["operators"]
]
observed = lean_path.read_text().splitlines()
if observed != expected:
    import difflib

    sys.stderr.writelines(
        difflib.unified_diff(
            [line + "\n" for line in expected],
            [line + "\n" for line in observed],
            fromfile=str(registry_path),
            tofile=str(lean_path),
        )
    )
    raise SystemExit(1)

primitive_ids = {
    operator["id"]
    for operator in registry["operators"]
    if operator["kind"] == "primitive"
}
for operator in registry["operators"]:
    if operator["kind"] == "primitive" and operator["basis"]:
        raise SystemExit(f"{operator['id']}: primitive operator has a basis")
    if operator["kind"] == "derived":
        if not operator["basis"]:
            raise SystemExit(f"{operator['id']}: derived operator has no basis")
        missing = set(operator["basis"]) - primitive_ids
        if missing:
            raise SystemExit(
                f"{operator['id']}: non-primitive or missing basis: {sorted(missing)}"
            )
PY
