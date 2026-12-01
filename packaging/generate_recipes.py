#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Generate conda-forge and Spack recipes for a tagged stdlib release."""

from __future__ import annotations

import argparse
import tarfile
from pathlib import Path

from release import release_checksum, validate_version


ROOT = Path(__file__).resolve().parent
TEMPLATES = {
    "conda-forge": (ROOT / "conda-forge" / "meta.yaml.in", Path("conda-forge/recipe/meta.yaml")),
    "spack": (ROOT / "spack" / "package.py.in", Path("spack/fortran-stdlib/package.py")),
}


def generate(version: str, output_dir: Path, force: bool = False) -> list[Path]:
    validate_version(version)
    destinations = [output_dir / destination for _, destination in TEMPLATES.values()]
    if not force:
        for path in destinations:
            if path.exists():
                raise FileExistsError(f"recipe already exists: {path}")
    checksum = release_checksum(version)
    rendered = [
        template.read_text(encoding="utf-8").replace("@VERSION@", version).replace("@SHA256@", checksum)
        for template, _ in TEMPLATES.values()
    ]
    for path, text in zip(destinations, rendered):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    return destinations


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version", help="release version without the leading v")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "recipes")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    try:
        paths = generate(args.version, args.output_dir, args.force)
    except (FileExistsError, OSError, ValueError, tarfile.TarError) as error:
        parser.error(str(error))
    for path in paths:
        print(path)


if __name__ == "__main__":
    main()
