#!/usr/bin/env python3
"""Export sequence priors for seqcheck infer, without evaluation labels or targets."""

import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--registry", type=Path, required=True)
    parser.add_argument(
        "--motifs",
        type=Path,
        required=True,
        help="JSON array of canonical sequence strings",
    )
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    registry = json.loads(args.registry.read_text())
    seen = set()
    catalogs = []
    for catalog in registry["catalogs"]:
        if catalog["sha256"] not in seen:
            path = Path(catalog["path"])
            if not path.is_absolute():
                path = args.registry.parent / path
            catalogs.append({"path": str(path.resolve()), "sha256": catalog["sha256"]})
            seen.add(catalog["sha256"])
    pack = {
        "schema_version": "0.1.0",
        "catalogs": catalogs,
        "motifs": json.loads(args.motifs.read_text()),
        "templates": registry["templates"],
    }
    with args.output.open("x") as stream:
        json.dump(pack, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
