#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Shared source-release metadata for package recipes."""

from __future__ import annotations

import hashlib
import io
import re
import tarfile
from urllib.request import urlopen


VERSION_RE = re.compile(r"^(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)$")
ARCHIVE_URL = "https://github.com/fortran-lang/stdlib/archive/refs/tags/v{version}.tar.gz"
EXPECTED_FILES = {"CMakeLists.txt", "VERSION", "config/CMakeLists.txt", "src/CMakeLists.txt"}


def validate_version(version: str) -> str:
    if not VERSION_RE.fullmatch(version):
        raise ValueError(f"invalid version {version!r}; expected MAJOR.MINOR.PATCH")
    return version


def download_archive(version: str) -> tuple[bytes, str]:
    validate_version(version)
    url = ARCHIVE_URL.format(version=version)
    with urlopen(url) as response:
        return response.read(), url


def validate_archive(data: bytes, version: str) -> None:
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        names = {name.split("/", 1)[1] for name in archive.getnames() if "/" in name}
        missing = EXPECTED_FILES - names
        if missing:
            raise ValueError(f"source archive is missing expected files: {', '.join(sorted(missing))}")
        version_file = archive.extractfile(next(name for name in archive.getnames() if name.endswith("/VERSION")))
        if version_file is None:
            raise ValueError("archive VERSION is not a regular file")
        archived_version = version_file.read().decode().strip()
        if archived_version != version:
            raise ValueError(f"archive VERSION is {archived_version!r}, expected {version!r}")


def release_checksum(version: str) -> str:
    data, _ = download_archive(version)
    validate_archive(data, version)
    return hashlib.sha256(data).hexdigest()
