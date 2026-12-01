#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Generate an EasyBuild recipe for a tagged stdlib release."""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from release import download_archive, validate_archive, validate_version


TOOLCHAIN_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_-]*$")
TOOLCHAIN_VERSION_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
BLAS_BACKENDS = {"builtin", "mkl"}


def validate_toolchain(name: str, version: str) -> tuple[str, str]:
    """Return an EasyBuild toolchain name and exact version after validation."""
    if not TOOLCHAIN_NAME_RE.fullmatch(name):
        raise ValueError(f"invalid toolchain name {name!r}")
    if not TOOLCHAIN_VERSION_RE.fullmatch(version):
        raise ValueError(f"invalid toolchain version {version!r}")
    return name, version


def validate_blas_backend(backend: str) -> str:
    """Return *backend* if it names a supported BLAS/LAPACK backend."""
    if backend not in BLAS_BACKENDS:
        choices = ", ".join(sorted(BLAS_BACKENDS))
        raise ValueError(f"invalid BLAS/LAPACK backend {backend!r}; expected one of {choices}")
    return backend


def render_recipe(template: str, version: str, toolchain: str, toolchain_version: str,
                  blas_backend: str, gcccore_version: str,
                  cmake_version: str, ninja_version: str, fypp_version: str,
                  fypp_toolchain_version: str | None, checksum: str) -> str:
    """Render an EasyConfig template."""
    return (template.replace("@VERSION@", version)
            .replace("@TOOLCHAIN@", toolchain)
            .replace("@TOOLCHAIN_VERSION@", toolchain_version)
            .replace("@BLAS_CONFIGOPTS@", blas_configopts(blas_backend))
            .replace("@BUILD_DEPENDENCIES@", build_dependencies(gcccore_version,
                                                                 cmake_version, ninja_version,
                                                                 fypp_version,
                                                                 fypp_toolchain_version))
            .replace("@CHECKSUM@", checksum))


def blas_configopts(backend: str) -> str:
    """Render CMake options that select and require the requested BLAS backend."""
    validate_blas_backend(backend)
    if backend == "mkl":
        options = ("-DFIND_BLAS=TRUE", "-DBLA_VENDOR=Intel10_64lp",
                   "-DCMAKE_REQUIRE_FIND_PACKAGE_BLAS=ON",
                   "-DCMAKE_REQUIRE_FIND_PACKAGE_LAPACK=ON")
    else:
        options = ("-DFIND_BLAS=FALSE",)
    return "\n".join(f"configopts += ' {option}'" for option in options)


def build_dependencies(gcccore_version: str, cmake_version: str = "3.27.6",
                       ninja_version: str = "1.11.1", fypp_version: str = "3.2",
                       fypp_toolchain_version: str | None = None) -> str:
    """Render EasyBuild build-tool dependencies under GCCcore."""
    validate_toolchain("GCCcore", gcccore_version)
    suffix = f", '', ('GCCcore', '{gcccore_version}')"
    fypp_suffix = suffix
    if fypp_toolchain_version is not None:
        validate_toolchain("GCCcore", fypp_toolchain_version)
        fypp_suffix = f", '', ('GCCcore', '{fypp_toolchain_version}')"
    return "[\n" + "\n".join(
        f"    ('{name}', '{tool_version}'{dependency_suffix}),"
        for name, tool_version, dependency_suffix in (
            ("CMake", cmake_version, suffix),
            ("Ninja", ninja_version, suffix),
            ("fypp", fypp_version, fypp_suffix),
        )
    ) + "\n]"


def recipe_path(output_dir: Path, version: str, toolchain: str, toolchain_version: str,
                blas_backend: str) -> Path:
    suffix = "-MKL" if blas_backend == "mkl" else ""
    return output_dir / f"Fortran-stdlib-{version}-{toolchain}-{toolchain_version}{suffix}.eb"


def generate(version: str, toolchain: str, toolchain_version: str, blas_backend: str,
             gcccore_version: str,
             cmake_version: str, ninja_version: str, fypp_version: str,
             fypp_toolchain_version: str | None,
             output_dir: Path, template_path: Path,
             force: bool = False) -> Path:
    """Generate a recipe for *version* and return its path."""
    validate_version(version)
    validate_toolchain(toolchain, toolchain_version)
    validate_blas_backend(blas_backend)
    data, _ = download_archive(version)
    validate_archive(data, version)
    destination = recipe_path(output_dir, version, toolchain, toolchain_version, blas_backend)
    if destination.exists() and not force:
        raise FileExistsError(f"recipe already exists: {destination}")
    checksum = hashlib.sha256(data).hexdigest()
    output_dir.mkdir(parents=True, exist_ok=True)
    template = template_path.read_text(encoding="utf-8")
    destination.write_text(render_recipe(template, version, toolchain, toolchain_version,
                                         blas_backend, gcccore_version,
                                         cmake_version, ninja_version, fypp_version,
                                         fypp_toolchain_version, checksum), encoding="utf-8")
    return destination


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("version")
    parser.add_argument("--toolchain", required=True, help="EasyBuild toolchain name")
    parser.add_argument("--toolchain-version", required=True, help="exact EasyBuild toolchain version")
    parser.add_argument("--blas-backend", choices=sorted(BLAS_BACKENDS), default="builtin")
    parser.add_argument("--gcccore-version", required=True, help="GCCcore version for build dependencies")
    parser.add_argument("--cmake-version", default="3.27.6")
    parser.add_argument("--ninja-version", default="1.11.1")
    parser.add_argument("--fypp-version", default="3.2")
    parser.add_argument("--fypp-toolchain-version")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).parent / "recipes")
    parser.add_argument("--template", type=Path, default=Path(__file__).parent / "templates/stdlib.eb.in")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()
    try:
        path = generate(args.version, args.toolchain, args.toolchain_version, args.blas_backend,
                        args.gcccore_version,
                        args.cmake_version, args.ninja_version, args.fypp_version,
                        args.fypp_toolchain_version,
                        args.output_dir, args.template, args.force)
    except (FileExistsError, OSError, ValueError, tarfile.TarError) as error:
        parser.error(str(error))
    print(path)


if __name__ == "__main__":
    main()
